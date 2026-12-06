# D2 history freeze and independent physical output progress

The exact histories are frozen at commit
`3fe28cf85dc03fa6ebeb99ce6a4cd5fcb1121f0f`, before all new independent output
runs: A=(0,0), B=(pi/2048,y*), with y* the unique root of the actual full
cubic functional. Both phase-rounding uncertainties are retained. The
midpoint input's cubic difference is bounded by2.010e-8; it is not identified
with the exact root. See configs/p5_D2_frozen_histories.yaml and
D2_FROZEN_HISTORIES.md.

Independent native published-source evaluation completed18 point-operator
checks across the three registered levels for all six variable interactions
of output modes44/42. It then completed the first fixed42 test projection
on576,1024 and2304 nodes. The unpolarized single-B complex pairings are:

| Level | H_V1a on its numerical frequency core |
|---|---|
| coarse | 7.000991734875089e-5 + 2.127943951305014e-5 i |
| medium | 7.037366620094917e-5 + 2.1389402084003633e-5 i |
| fine | 7.046283124255644e-5 + 2.1416327395332995e-5 i |

These are actual compact-input source integrals, not a center-frequency
kernel multiplied by a guessed Gaussian factor. Their Fourier measure
(2pi)^-2 was checked against an independent time-domain Parseval integral.
The physical full difference requires both additional interactions:

    Hdelta=2[(exp(-ih)-1)(H_V1a+H_V1b)
                     +(exp(i(y*-h))-1)H_V2],
    ||delta N42||_pair >= 2|Hdelta|.

The other interactions and all frequency complements have NOT been set
to zero. Direct full-source positive majorants, using the reviewed R-free
overlap transfer, yield conservative H bounds6.1366 and0.88335. They are
far too broad to certify waveform separation. This failed certification
is retained in data/raw/p5/D2_N42_other_pairing_majorants_v1.

A new exact union7/core request manifest is prepared to tighten those
bounds with495 canonical profiles and6166 continuous source-kernel cells.
Every uncomputed/soft/noncompact part retains its original positive bound.
The physical histories, full source, unit-news convention, zero-past
conditions and scientific thresholds are unchanged.

Independent review found no Critical/Important issue in the freeze,
normalization, mode inventory, physical-pairing factors or partial-scope
labels. Configuration drift is now rejected. Three-level data and source
archives are retained. The numerical core values alone do not give a
complete-waveform norm lower bound. Main-core complements, remaining
interactions, phase uncertainty and numerical controls must be combined
before P5.7 can pass. All scientific gate flags remain false.
