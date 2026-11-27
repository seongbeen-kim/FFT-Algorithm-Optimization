# FFT Algorithm Optimization

## AD-FWFFT (Anomaly Detection Frequency-Weighted FFT)

A frequency-weighted adaptive FFT algorithm for anomaly detection in repetitive signals, developed for a university Data Structures and Algorithms course.

## Implemented Features

- Radix-2 DIT FFT
- Butterfly Directed Acyclic Graph (DAG)
- Graph-based FFT pruning
- Twiddle-factor caching
- Adaptive execution plan selection
- Normal frequency pattern learning
- Anomaly history-based frequency selection
- Periodic full-spectrum scanning

## Experimental Results

- Normal dominant component detection: 100%
- Complex multiplication reduction: 62.77%
- Processing time reduction against baseline: 89.50%
- Persistent anomaly recall: 97.74%
- Known component drop detection: 100%
- Direct DFT verification: 8,226 checks passed

These results were obtained using synthetic signals. Short-duration anomalies between full-spectrum scans may remain undetected.

## Source Code

[Final AD-FWFFT Implementation](./AD-FWFFT_GitHub_upload/AD-FWFFT)

## Build and Run

Environment: Linux / WSL, GCC, GNU Make, C11.

```bash
cd AD-FWFFT_GitHub_upload/AD-FWFFT
make
make test
make run
```

Experimental results are generated in the `results` directory.


## Development Status

- Phase 1: Baseline FFT — Completed
- Phase 2: FFT optimization — Completed
- Phase 3: AD-FWFFT implementation — Completed
- Phase 4: Synthetic signal validation — Completed

Future work: real motor signal validation, short-duration anomaly detection, and embedded system implementation.
