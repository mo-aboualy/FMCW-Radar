# FMCW Radar Simulation — Range & Velocity Detection in MATLAB

A complete simulation of a **Frequency-Modulated Continuous-Wave (FMCW) radar** system built from scratch in MATLAB. The simulation models the full signal chain: chirp generation → target reflection → mixing → Range FFT → Range-Doppler Map → peak detection, evaluated under both ideal and noisy conditions.

---

## Table of Contents

- [What is FMCW Radar?](#what-is-fmcw-radar)
- [System Parameters](#system-parameters)
- [How the Simulation Works](#how-the-simulation-works)
- [Signal Processing Pipeline](#signal-processing-pipeline)
- [Outputs & Figures](#outputs--figures)
- [Noise Analysis](#noise-analysis)
- [Results Summary](#results-summary)
- [How to Run](#how-to-run)
- [Requirements](#requirements)

---

## What is FMCW Radar?

FMCW radar transmits a signal whose frequency increases linearly over time — this is called a **chirp**. When the chirp hits a target and reflects back, it arrives delayed by a time `τ = 2R/c` (proportional to the target's range). Mixing the received signal with the transmitted signal produces a low-frequency **beat signal** whose frequency directly encodes the target's range.

By transmitting multiple chirps and observing how the phase evolves across them (slow time), the radar can also extract the **Doppler shift** caused by a moving target, giving both range and velocity simultaneously.

```
Transmit Chirp:    frequency ramps from f_min → f_max over t_chirp
Received Echo:     same chirp, delayed by τ and phase-shifted by Doppler
Beat Signal:       Tx × conj(Rx) → low-frequency tone ∝ range + Doppler
```

---

## System Parameters

| Parameter | Value | Notes |
|---|---|---|
| Carrier frequency | 76.5 GHz | Automotive radar band |
| Bandwidth | 1 GHz | Sets range resolution |
| Chirp duration (T_chirp) | 8 µs | No idle time (PRI = T_chirp) |
| Chirp slope | 125 MHz/µs | B / T_chirp |
| ADC sampling rate | 1 GHz | 1 ns per sample |
| Samples per chirp | 8000 | floor(T_chirp × f_s) |
| Number of chirps | 128 | Sets Doppler resolution |
| Range FFT size | 4096 points | Zero-padded for resolution |
| Doppler FFT size | 1024 points | |

**Range resolution** = c / (2B) = **0.15 m**

**Maximum unambiguous velocity** = c / (4 × f_c × PRI) ≈ **±14.7 m/s**

---

## How the Simulation Works

### Target Scenario

Two targets are defined with known ground-truth values:

| Target | Range | Velocity | Direction |
|---|---|---|---|
| Target 1 | 100 m | +10 m/s | Moving away |
| Target 2 | 180 m | −5 m/s | Approaching |

### Simulation Cases

The script runs the **same scenario four times** under different SNR conditions:

| Case | SNR | Description |
|---|---|---|
| 1 | Ideal | No noise — clean signal |
| 2 | 10 dB | Moderate noise |
| 3 | 5 dB | High noise |
| 4 | −0.2 dB | Noise power ≈ signal power (stress test) |

Each case produces 5 figures, so **20 figures total** are generated.

---

## Signal Processing Pipeline

```
┌─────────────────────────────────────────────────────────────────┐
│  1. Chirp Generation (Tx)                                       │
│     phase_tx = 2π [ f_min·t + ½·slope·t² ]                    │
│     x_tx = exp(j·phase_tx)   → complex chirp per sweep         │
└───────────────────────────┬─────────────────────────────────────┘
                            │
┌───────────────────────────▼─────────────────────────────────────┐
│  2. Received Signal (Rx) — Per Target                           │
│     τ = 2R/c              → time delay                          │
│     f_d = 2V·f_c/c        → Doppler shift                       │
│     phase_rx = 2π [ f_min·(t−τ) + ½·slope·(t−τ)² ] − 2π·f_d  │
│     y_rx = Σ exp(j·phase_rx)  over all targets                  │
└───────────────────────────┬─────────────────────────────────────┘
                            │
┌───────────────────────────▼─────────────────────────────────────┐
│  3. Noise Addition                                              │
│     AWGN: noise variance = signal_power / 10^(SNR/10)          │
│     y_rx_noisy = y_rx + complex Gaussian noise                  │
└───────────────────────────┬─────────────────────────────────────┘
                            │
┌───────────────────────────▼─────────────────────────────────────┐
│  4. Mixing (De-chirp)                                           │
│     z_beat = x_tx × conj(y_rx_noisy)                           │
│     → low-frequency beat tone per target                        │
└───────────────────────────┬─────────────────────────────────────┘
                            │
┌───────────────────────────▼─────────────────────────────────────┐
│  5. Reshape into 2D Matrix                                      │
│     Rows    → fast time  (samples within a chirp) = range axis  │
│     Columns → slow time  (chirp index)            = Doppler axis│
└───────────────────────────┬─────────────────────────────────────┘
                            │
         ┌──────────────────┼──────────────────┐
         ▼                                     ▼
┌─────────────────┐                  ┌──────────────────────┐
│ 6. Range FFT    │                  │ 7. Range-Doppler FFT │
│  FFT along rows │                  │  2D FFT on matrix    │
│  + Hamming win  │                  │  + 2D Hamming win    │
│  → range profile│                  │  → RD Map            │
└────────┬────────┘                  └──────────┬───────────┘
         ▼                                      ▼
┌─────────────────┐                  ┌──────────────────────┐
│ 8. Peak Finding │                  │ 9. Peak Finding      │
│  findpeaks on   │                  │  Sort pixels by mag  │
│  averaged range │                  │  → estimate R and V  │
│  profile (dB)   │                  │  for both targets    │
└─────────────────┘                  └──────────────────────┘
```

### Key Processing Decisions

**Hamming window** — applied before FFT to reduce spectral sidelobes. Without it, strong targets can mask weaker ones nearby.

**Zero-padding to 4096** — the ADC captures 8000 samples/chirp. Zero-padding the FFT to 4096 (less than 8000) is used here for a finer frequency grid, which increases apparent resolution without adding real data. The true range resolution is still set by bandwidth.

**Averaging range profiles across chirps** — taking the mean across 128 chirps before peak detection smooths out noise, improving SNR by ~21 dB (10·log₁₀(128)).

**Doppler extraction** — after the 2D FFT (Range-Doppler map), peaks are found by sorting all pixels in descending magnitude and selecting the two strongest pixels that are at least 5 pixels apart (to avoid picking the same target twice).

---

## Outputs & Figures

Each simulation case generates 5 figures:

### Figure 1 — Transmitted Chirp Characteristics
- Instantaneous frequency vs. time (showing the sawtooth ramp across 4 chirps)
- Full time-domain waveform
- Zoomed waveform (first 600 ns) to show the carrier oscillation

### Figure 2 — Tx vs Rx Comparison
- Frequency of Tx and Rx overlaid — the time offset between them is visible and equals `τ = 2R/c`
- Time-domain received signal (with or without noise depending on case)

### Figure 3 — Range Detection
- Range FFT magnitude in dB (averaged across all chirps)
- Detected peaks marked with their estimated range in meters

### Figure 4 — Range-Doppler Map
- 2D heatmap: X-axis = velocity (m/s), Y-axis = range (m), color = power (dB)
- Both targets marked with white crosses showing estimated (range, velocity)

### Figure 5 — Doppler Spectrum Slices
- Velocity profile extracted at each target's range bin
- Detected velocity peaks marked in dB scale

### Console Output

For each case, the script prints a formatted table:

```
--- Ideal (Clean) ---
Target # | true range | True Vel | Est Vel | Error | Movement Status
 1 |  100.00 |   10.00 |   10.05 | 0.0500 | Going away
 2 |  180.00 |   -5.00 |   -4.97 | 0.0300 | Approaching
```

---

## Noise Analysis

The simulation tests three SNR levels to study detection robustness:

| SNR | Effect |
|---|---|
| Ideal | Perfect separation of both targets on all plots |
| 10 dB | Targets still clearly visible; minor noise floor raise |
| 5 dB | Targets detectable but noise floor noticeably elevated |
| −0.2 dB | Signal power ≈ noise power — stress test for the detector |

The Range FFT averaging across 128 chirps provides a **coherent processing gain** that significantly improves detection at low SNR, demonstrating why radar systems use multiple pulse integration.

---

## Results Summary

Under ideal conditions, the simulation correctly estimates:

| Target | True Range | Estimated | True Velocity | Estimated |
|---|---|---|---|---|
| Target 1 | 100.0 m | ~100 m | +10.0 m/s | ~+10 m/s |
| Target 2 | 180.0 m | ~180 m | −5.0 m/s | ~−5 m/s |

Estimation accuracy degrades gracefully as SNR decreases, with the −0.2 dB case serving as a lower-bound robustness check.

---

## How to Run

1. Clone the repository:
```bash
git clone https://github.com/mo-aboualy/FMCW-Radar.git
cd FMCW-Radar
```

2. Open MATLAB and navigate to the project folder.

3. Run the script:
```matlab
run('FMCW.m')
```

4. MATLAB will generate 20 figures (5 per SNR case) and print detection results to the console.

> **Tip:** Use `close all` before re-running to clear previous figures.

---

## Requirements

- MATLAB R2020a or later (no additional toolboxes required)
- Signal Processing Toolbox — used for `findpeaks()`, `hamming()`
- Standard MATLAB functions: `fft`, `fft2`, `fftshift`, `reshape`, `imagesc`

---

## Author

**Mohamed Aboualy**  
Electronics & Electrical Communication Engineering  
Cairo University
