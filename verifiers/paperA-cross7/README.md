# Ancillary files: The tensor rank of the seven-dimensional cross product

Certificates and verifiers for the statements proved with computer assistance. Each Python verifier uses only the standard
library, rebuilds the tensor from its definition and prints a line starting with RESULT or VERIFIED. Run each from its own
folder; `-I` keeps Python from loading anything else. Tested with Python 3.9.

| Statement | Folder | Command | Time |
|---|---|---|---|
| Theorem 2: R(x7) <= 18, rational | `theorem2_rank18/` | `python3 -I verify_rank18_rational.py cross7_rank18_rational.json` | < 1 s |
| Split form: rank <= 18, rational (Section 4) | `split_form/` | `python3 -I verify_split_rank18.py cross7split_rank18_rational.json` | < 1 s |
| Proposition 4.1: split form has rank <= 17 | `split_form/` | `python3 -I b14_s17_verify.py cert_split_rank17_rational.json` | < 1 s |
| Rank-19 certificate (Section 4) | `rank19/` | `python3 -I verify_certificate.py certificate_cross7_r19.json` | 2 s |
| Theorem 3, upper bound: complex border rank <= 14 | `theorem3_border14/` | `python3 -I b14_verify_nf.py cert_klaurent_rank14_1_1_m4.json` | < 1 s |
| Proposition 5.1: real border rank of x7 <= 17 | `real_border/` | `python3 -I b14_verify_real.py cert_real17.json` | < 1 s |
| Proposition 5.4: real border rank of the split form <= 15 | `real_border/` | `python3 -I b14_split_verify_real.py b14_split_cert_real15_1_1_m4.json` | < 1 s |
| Theorem 3, lower bound: complex border rank >= 14 | `theorem3_lower_bound_sage/` | `sage x7_setup.sage` then `sage x7_run.sage 13 0 1` | 1 s |

The last row needs SageMath (tested with 10.10). `x7_run.sage 13 0 1` lists the 40 pieces of Borel-stable candidates at r = 13
and reports that none passes both tests. `x7_bruteforce.sage` and `x7_independent.sage` are the two finite-field checks;
`x7_forcing_check.sage`, `x7_lemmaC.sage` and `x7_lemmaD_special.sage` are the machine checks of the proof by hand.

`SHA256SUMS` lists the checksum of every file.
