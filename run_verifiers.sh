#!/bin/sh
# Runs every Python verifier (standard library only) and checks the SHA-256 checksums.
# The two SageMath checks are listed in verifiers/*/README.md and are not run here.
cd "$(dirname "$0")/verifiers" || exit 1
fail=0
run() { # folder, command...
  dir=$1; shift
  printf '\n== %s: %s\n' "$dir" "$*"
  ( cd "$dir" && "$@" ) || { echo "FAILED: $dir $*"; fail=1; }
}
for d in paperA-cross7 paperB-octonions; do
  printf '\n== checksums: %s\n' "$d"
  ( cd "$d" && shasum -a 256 -c SHA256SUMS --quiet ) && echo "all files match" || fail=1
done
run paperA-cross7/theorem2_rank18     python3 -I verify_rank18_rational.py cross7_rank18_rational.json
run paperA-cross7/split_form          python3 -I verify_split_rank18.py cross7split_rank18_rational.json
run paperA-cross7/split_form          python3 -I b14_s17_verify.py cert_split_rank17_rational.json
run paperA-cross7/rank19              python3 -I verify_certificate.py certificate_cross7_r19.json
run paperA-cross7/theorem3_border14   python3 -I b14_verify_nf.py cert_klaurent_rank14_1_1_m4.json
run paperA-cross7/real_border         python3 -I b14_verify_real.py cert_real17.json
run paperA-cross7/real_border         python3 -I b14_split_verify_real.py b14_split_cert_real15_1_1_m4.json
run paperB-octonions/theorem1_tau_copies python3 -I verify_tauq.py certificate_tau3_r20.json
run paperB-octonions/theorem1_tau_copies python3 -I verify_tauq.py certificate_tau1_r7.json
run paperB-octonions/theorem3_border18   python3 -I rv_border_verify.py border18_certificate.json
echo
[ $fail -eq 0 ] && echo "All checks ran without error." || echo "Some checks FAILED."
exit $fail
