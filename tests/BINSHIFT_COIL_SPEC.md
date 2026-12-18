# Receive-coil check of the readout displacement sign

Codex (GPT-6), 18 December 2026.

A negative displacement means that the image appears at a smaller row than the estimated source. For example, at +4.5 kHz the negative model predicts 50 − 0.520 × 4.5 = 47.66 for a source at row 50. Use this check on each of the 18 phantom acquisitions separately. All indices start at zero except echo numbers. Bounds are inclusive unless marked otherwise.

## Reconstruct complex images

Read the final little-endian VD measurement (directory count at byte 4, entries of 152 bytes from byte 8, 64-bit measurement offset at entry byte 8). Skip the header by its initial 32-bit length. Read 936 or 1560 imaging records of 16,832 bytes, stopping before the end flag. Skip 192 bytes per record and 32 per channel, then read 100 float32 real–imaginary pairs for each of 20 channels. Preserve channel and sample order and complex sign. Echo (1–13) varies fastest, then frequency (−900, −2700, −4500, 4500, 2700, 900, −1800, −3600, −5400, 3600, 0, 1800 Hz), then shot.

Use echo 1 (8 ms) for the centre and echoes 5–13 for the shared outer lines. In this order let $j=0,\ldots,9$ index the ten groups. Readout samples fill rows. Add 50 to these phase encodes to obtain columns, in shot order within each group:

* Full (10 shots): consecutive integers −5−5j through −1−5j, then 5j through 4+5j.
* Partial (6 shots): −3 through 2, then −9 through −4. For $j=2,\ldots,9$ use five consecutive integers starting at $6j-9$, followed by −10 for $j=2$ or $6j-10$ otherwise.

Zero-fill missing columns to avoid imposing a phase prior. Multiply each axis by $0.54-0.46\cos(2\pi n/100)$ to suppress ringing. Apply a centred two-dimensional inverse Fourier transform (positive exponent, divide by 10,000, half-array shifts before and after).

## Fit and score

Let $z$ be the complex channel vector, $a=\|z\|_2$ and $P=zz^H/a^2$, where $H$ denotes conjugate transpose. This matrix removes common amplitude and phase. Restrict rows to 28–77. Train on 0 Hz, columns 33–44 and 56–67, $a>4\times10^{-6}$. Fit each matrix entry by unweighted least squares using all monomials through total degree 3 in $(r-50)/20,(c-50)/20$. No end symmetry is imposed.

Hold out columns 46–54. To reduce overlap with the central bin, test all nine bins with $|f|\ge1800$ Hz. Retain each bin-pixel with $a>0.45\times10^{-6}$ once for all models. Record empty bins. For displacement $d$, evaluate the fitted matrix $Q$ at $(r-d,c)$. Score by $\operatorname{Re}\operatorname{tr}(P^H Q)/(\|P\|_F\|Q\|_F)$ using Frobenius norms. With $F=f/1000$ in kHz, compare the pooled means weighted by $w=a^2$ at $d=\beta F$ for $\beta=-0.520,0,+0.520$ rows/kHz (100 samples × 5.2 μs). Count strict wins over each alternative and both together.

Independently maximize each point's score over +5 to −5 rows in steps of 0.1, taking the first maximum. Compute $\sum wF\hat d/\sum wF^2$ overall and separately by frequency sign. Summarize across acquisitions without weighting. Divide absolute values of the signed median, minimum and maximum by 0.520 for percentages. Refit and test independently within each end ($r<50$, $r\ge50$).

## Controls and scope

For the control axis use $(r,c-d)$. For blind sign checks multiply zero-bin data by $\exp[-2\pi i s(n-49.5)/100]$ for $s=+2,-2,0$. Confirm the shift by whole-image circular correlation of channel norms. With the original fit, average point estimates in the held-out strip weighted by $a^2$, using the zero-bin cutoff $a>4\times10^{-6}$. Accept estimates in [1.6, 2.4], [−2.4, −1.6] and [−0.3, 0.3] rows, respectively, for every acquisition. Shared source data simplify this test.

Repeat separately with degree 2 or 4, half or twice the test cutoff, echo 2 replacing echo 1, exchanged column masks, or the unwindowed repository path. For the latter use direct inversion for Full. For partial data reverse columns. Fix phase from inversion with the readout window above and a 23-point symmetric Hann window without endpoints on columns 39–59, zero elsewhere. Combine this phase with the unwindowed magnitude. Repeat 30 times: transform forward, restore measured columns 0–59, invert and reimpose phase. Transform forward, restore 0–53, blend measured and estimated columns 54–59 with measured weights 8–13 of a symmetric 15-point Hann window. Undo reversal and invert. Compare channel norms to saved images by relative Euclidean error (each of 216 images ≤ 10⁻⁶, saved image in denominator).

Interpretation requires stable relative sensitivities, a usable zero-bin reference, correct frequency labels, negligible receiver tracking and a smooth model valid in the held-out region. Spectral mixing, slice weighting, geometric distortion and weak signals can bias localization. These data do not directly compare paired demodulations or identify a hardware convention.
