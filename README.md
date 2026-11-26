# DSP with MATLAB

Discrete-time signal processing examples in MATLAB: signals, LTI systems, frequency response, the DTFT, the DFT/FFT and windowing.

Every script runs with **base MATLAB only** (no Signal Processing Toolbox). Frequency responses, windows and circular convolution are computed directly from their definitions. Each script saves its plots to a `figures/` folder next to it.

<p align="center">
  <img src="04-dft-fft/figures/tone_resolution.png" width="48%" alt="Two-tone resolution with rectangular and Hann windows">
  <img src="03-frequency-response/figures/frequency_response.png" width="48%" alt="Frequency response of a second-order resonator">
</p>
<p align="center">
  <img src="04-dft-fft/figures/zero_padding.png" width="48%" alt="Zero padding samples the same DTFT more densely">
  <img src="diagrams/figures/fft_butterfly.png" width="48%" alt="Radix-2 FFT signal-flow graph">
</p>

## Contents

| Folder | Script | What it shows |
|---|---|---|
| [`01-discrete-time-signals`](01-discrete-time-signals) | `periodicity_power_even_odd.m` | Fundamental period of a sum of sinusoids, average power (analytic vs. numeric), even/odd decomposition |
| [`02-lti-systems`](02-lti-systems) | `system_properties.m` | Output of an FIR system, time-shift test, numerical counter-examples for linearity and time-invariance |
| | `cascade_convolution.m` | FIR + IIR cascade, impulse response in closed form, BIBO stability, convolution |
| [`03-frequency-response`](03-frequency-response) | `resonator_filter.m` | Second-order resonator with a notch: impulse response, magnitude/phase, pole-zero plot, steady-state response to sinusoids |
| | `dtft_properties.m` | DTFT of an exponential, Parseval's theorem, time delay as linear phase, modulation, Dirichlet kernel of a rectangular pulse |
| [`04-dft-fft`](04-dft-fft) | `dft_fft_analysis.m` | DFT as samples of the DTFT, spectral leakage, zero padding, two-tone resolution with rectangular and Hann windows, circular vs. linear convolution |
| [`diagrams`](diagrams) | `draw_diagrams.m` | Block diagrams and a radix-2 FFT butterfly drawn with plain MATLAB graphics |

## Key results

- **Frequency resolution comes from record length, not from zero padding.** Zero padding to N = 8, 16, 32 only samples the same DTFT more densely. Two tones 0.05π apart need about L ≥ 2π/0.05π = 40 samples with a rectangular window. At L = 64 a Hann window almost merges them, but its side lobes are far lower: the resolution vs. leakage trade-off.
- **Spectral leakage.** A tone at 0.25π lies exactly on an 8-point DFT bin and gives clean lines. Moving it to 0.3π (1.2 cycles per record) spreads energy into every bin.
- **Resonator with a notch.** y[n] − 1.2y[n−1] + 0.72y[n−2] = x[n] + x[n−2] has poles 0.85e^{±jπ/4} and zeros at ±j. The predicted steady-state output A·|H|·cos(ω₀n + φ + ∠H) matches `filter()` to within 1e-12.
- **Parseval's theorem.** For x[n] = 0.7ⁿu[n], Σ|x[n]|² and (1/2π)∫|X(e^{jω})|²dω both give 1/(1 − 0.49) = 1.9608.
- **Cascade systems.** h[n] = δ[n] + 2.5δ[n−1] + 9(0.5)ⁿu[n−2] (closed form) matches both `conv()` and `filter()` exactly, and Σ|h[n]| = 8.

## Running

```matlab
cd 04-dft-fft
dft_fft_analysis
```

Tested with MATLAB R2024b. Numerical checks are printed to the Command Window.

## Background

Based on exercises from an undergraduate Digital Signal Processing course. The code and plots were developed with the help of an AI assistant; all results were checked against the analytic solutions.
