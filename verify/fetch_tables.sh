#!/bin/sh
# Fetch the Internet Archive copies (29 April 2025) of Williford's tables of feasible Q-polynomial schemes, used by
# qpoly_frame_exact.py and galois_sums_exact.py, and check them against the SHA-256 sums of the copies we used.
# The live uwyo.edu pages returned HTTP 500 when we checked. The tables are not redistributed here; the id_ suffix
# asks the archive for the original HTML.
set -e
D="$(cd "$(dirname "$0")/.." && pwd)/tables"
mkdir -p "$D"; cd "$D"
for T in qprim3table tableqbip4 tableqbip5; do
  curl -sL -o "wb25_$T.html" "https://web.archive.org/web/20250429id_/https://www.uwyo.edu/jwilliford/files/data/$T.html"
done
cat > SHA256SUMS <<'SUMS'
ba8cbd0682662e7e2f23d4ebf690dd353ef0668a3c727f825cea0912693c80ce  wb25_qprim3table.html
1f8c24604929a53eccc56c15dd46da9ea04e8cd1ec598be98cacc002889b436e  wb25_tableqbip4.html
cd45505d11a0fade446bf8e03e304d709db60861729fa94afb440fb23601a69b  wb25_tableqbip5.html
SUMS
sha256sum -c SHA256SUMS
