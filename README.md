# DTMF Encoder and Decoder (MATLAB)

A MATLAB implementation of DTMF (touch-tone) signalling. Each key is
a sum of one low-frequency and one high-frequency sine, and the decoder
recovers the key by finding the strongest tone in each group.

## What it does
- Encodes a keypad message (default "4085") into a DTMF signal at fs = 8 kHz
- Decodes it with the FFT and with the Goertzel algorithm
- Measures decoding accuracy vs SNR (-30 to 0 dB, 200 random messages per point)
- Demonstrates aliasing when the sampling rate is below the Nyquist rate

## How to run
1. Open MATLAB (R2016b or newer)
2. Put dtmf_simple.m in your working folder
3. Type dtmf_simple in the Command Window

Expected console output:
Sent    : 4085
FFT     : 4085
Goertzel: 4085

## Results
![Signal and spectrum](fig1_signal_spectrum.png)
![Accuracy vs SNR](fig2_accuracy_vs_snr.png)
![Aliasing](fig3_aliasing.png)

## Concepts used
Sampling and aliasing, DFT/FFT, Goertzel algorithm, noise and SNR.

## Tools
MATLAB
