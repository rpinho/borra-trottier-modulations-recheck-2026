# Response to referee round 2

- **M1 (what the null is a null of).** New section "What the null is a null of" leads RESULT.md. Regression to the mean
  is withdrawn as an explanation of the C2 gap; the run2d families are stated (26, 104; byte-identity unchecked). Post hoc,
  a literal-BT16 variant (F_λ, no masking, no trim, fixed 250-bin box with peak) brings our SDSS scale to median 4.70 with
  81/228 above 5.0, and leaves LAMOST unchanged (r 0.377) and A5 repeats at r 0.576 (p 0.04)
  (`scripts/variant_lit.py`, `results/variant_lit_summary.json`). Amplitude anchors now say "our statistic".
- **M2 (power floors).** Added 0.3% intrinsic for LAMOST (p 0.45) and DESI (p 0.05); the Answer table gives the floor per
  sample (LAMOST and DESI 0.5%, A5 0.3%).
- **M3 (A5 reading, title, per-star wording).** "Single-exposure fluctuation" is replaced by "exposure-dependent effect,
  not shown to be photon noise", with the systematic and time-variable alternatives and the heavy-tail argument; "no
  evidence of persistence" rather than exclusion below the floor; title names our statistic and the post-outcome status of
  A4/A5; per-star wording replaced; `results/star_coverage.csv` added.
- MINOR: A5 drops listed with reasons and the unstated control filters disclosed; DESI-deficit sentence corrected; the
  energy → amplitude conversion shown; star overlaps stated.
