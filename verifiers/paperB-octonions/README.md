# Ancillary files: The octonion threshold and the complex border rank of octonion multiplication

Certificates and verifiers for the statements proved with computer assistance. Each Python verifier uses only the standard
library, rebuilds the tensor from its definition and prints a line starting with VERIFIED. Run each from its own folder.
Tested with Python 3.9.

| Statement | Folder | Command | Time |
|---|---|---|---|
| Theorem 1: three copies of tau sharing a factor have rank <= 20 | `theorem1_tau_copies/` | `python3 -I verify_tauq.py certificate_tau3_r20.json` | 3 s |
| R(tau) <= 7 | `theorem1_tau_copies/` | `python3 -I verify_tauq.py certificate_tau1_r7.json` | < 1 s |
| Theorem 3: complex border rank of the octonions <= 18 | `theorem3_border18/` | `python3 -I rv_border_verify.py border18_certificate.json` | 1 s |
| Theorem 2: complex border rank of the octonions >= 16 | `theorem2_lower_bound_sage/` | `sage ex_setup.sage` then `sage ex_r15.sage 15` then `sage ex_check15.sage 15` | about 4 min |

The last row needs SageMath (tested with 10.10).

`SHA256SUMS` lists the checksum of every file.
