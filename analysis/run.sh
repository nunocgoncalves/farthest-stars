#!/usr/bin/env bash
# Reproduce every number behind the site's labels.
#   ./run.sh fetch   download the catalogues into cat/ (about 330 MB)
#   ./run.sh check   measure both photos against the committed plate solutions (solution/), write out/
#   ./run.sh solve   re-derive the plate solutions from scratch (out/, and solution/ for committing)
#   ./run.sh jpl     ask NASA/JPL which asteroids and comets are in the frames (network; writes research/)
#   ./run.sh gaia    check leftover sources, researched temperatures and spins against Gaia DR3 and TESS (network, lsdb; writes research/)
#   ./run.sh site    write the site's star files (../public/assets/stars/) and results.json from out/
#   ./run.sh         fetch + check + site
set -euo pipefail
cd "$(dirname "$0")"; A=$PWD; mkdir -p cat out
py() { (cd "$A/out" && python3 "$A/$@"); }

fetch() {
  get() { [ -s "cat/$1" ] || curl -fL --retry 3 -o "cat/$1" "$2"; }
  get hyg.csv          https://raw.githubusercontent.com/astronexus/HYG-Database/main/hyg/CURRENT/hygdata_v41.csv
  get athyg_v32-1.csv.gz https://raw.githubusercontent.com/astronexus/ATHYG-Database/main/data/athyg_v32-1.csv.gz
  get athyg_v32-2.csv.gz https://raw.githubusercontent.com/astronexus/ATHYG-Database/main/data/athyg_v32-2.csv.gz
  get NGC.csv          https://raw.githubusercontent.com/mattiaverga/OpenNGC/master/database_files/NGC.csv
  get addendum.csv     https://raw.githubusercontent.com/mattiaverga/OpenNGC/master/database_files/addendum.csv
  get ssystem_minor.ini https://raw.githubusercontent.com/Stellarium/stellarium/master/data/ssystem_minor.ini
  get gcvs.cat         https://raw.githubusercontent.com/Stellarium/stellarium/master/stars/hip_gaia3/gcvs.cat
  [ -s cat/athyg_field.pkl ] || python3 extract_athyg.py
}

detect() {                       # star detection + a first polynomial fit
  py solve2.py wide 5
  py solve2.py tele 4 0 8 9
}

solve() {                        # lens model: gnomonic + radial distortion + affine, then a residual grid
  detect
  py solve3.py wide 5 9.5
  py physfit.py wide 1700; py solve4.py wide 1700 9.5
  py physfit.py tele 0;    py solve4.py tele 0 10.5
  py rmax2.py
  cp out/wide_final.json out/tele_final.json solution/   # the solutions check uses from now on, committed
}

check() {
  [ -s out/wide_det2.npy ] && [ -s out/tele_det2.npy ] || detect
  for n in wide tele; do [ -s out/${n}_final.json ] || cp solution/${n}_final.json out/; done
  (cd out && VLIM=9.0 python3 "$A/verify2.py" wide > verify_wide.log) &
  (cd out && VLIM=10.0 python3 "$A/verify2.py" tele > verify_tele.log)
  wait
  for n in wide tele; do   # first processing of the same frames, for checks that compare versions
    [ -s out/$n-v1.jpg ] || git -C .. show 052866a:img/$n.jpg > out/$n-v1.jpg 2>/dev/null || rm -f out/$n-v1.jpg
  done
  for s in decoy pmtest spotcheck varstars blindvar discover farthest galaxymap minorbodies clusters crosscheck; do
    py $s.py > out/$s.log
    echo "  $s: done"
  done
  tail -n 25 out/verify_wide.log out/verify_tele.log
}

site() {
  py build_site_data.py
}

for step in "${@:-all}"; do       # several steps run in the order given: ./run.sh solve check site
  case "$step" in
    fetch) fetch ;; detect) detect ;; solve) solve ;; check) check ;; jpl) py jpl_sweep.py ;; gaia) py transients.py; py gaia_facts.py; py tess_rotation.py ;; site) site ;;
    all) fetch; check; site ;;
    *) echo "usage: $0 [fetch|solve|check|jpl|site]..."; exit 1 ;;
  esac
done
