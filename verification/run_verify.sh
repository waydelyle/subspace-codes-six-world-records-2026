#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMPDIR_VER="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_VER"' EXIT

CXX="${CXX:-clang++}"
BIN="$TMPDIR_VER/verify_cdc"

echo "=== 1. Compiling hardened verify_cdc.cpp ($CXX -std=c++20 -O3 -Wall -Wextra) ==="
"$CXX" -std=c++20 -O3 -Wall -Wextra "$ROOT/verification/verify_cdc.cpp" -o "$BIN"

echo ""
echo "=== 2. Exhaustive verification of all 7 witness files (6 world records) ==="
"$BIN" "$ROOT/witnesses/witness_a2_12_6_4_66889_explicit.txt" --expect-size 66889
"$BIN" "$ROOT/witnesses/witness_a2_12_6_4_66889_lmrd.txt"     --expect-size 66889
"$BIN" "$ROOT/witnesses/witness_a2_13_8_6_2097485_lmrd.txt"   --expect-size 2097485
"$BIN" "$ROOT/witnesses/witness_a2_15_8_5_1052749_lmrd.txt"   --expect-size 1052749
"$BIN" "$ROOT/witnesses/witness_a2_14_8_6_16779097_lmrd.txt"  --expect-size 16779097
"$BIN" "$ROOT/witnesses/witness_a2_13_6_5_16855591_lmrd.txt"  --expect-size 16855591
"$BIN" "$ROOT/witnesses/witness_a3_10_6_5_14350117_lmrd.txt"  --expect-size 14350117

echo ""
echo "=== 3. Hostile negative controls (all MUST be rejected) ==="
python3 - "$BIN" "$ROOT/witnesses/witness_a2_12_6_4_66889_lmrd.txt" "$ROOT/witnesses/witness_a3_10_6_5_14350117_lmrd.txt" "$TMPDIR_VER" <<'PY'
import subprocess
import sys
from pathlib import Path

bin_path = sys.argv[1]
w_bin = Path(sys.argv[2]).read_text().splitlines()
w_ter = Path(sys.argv[3]).read_text().splitlines()
tmp = Path(sys.argv[4])

def expect_reject(name, path, extra_args=None):
    cmd = [bin_path, str(path)] + (extra_args or [])
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode == 0:
        print(f"ERROR: negative control '{name}' unexpectedly PASSED!", file=sys.stderr)
        sys.exit(1)
    first_err = (res.stderr.strip().splitlines() or ["(no stderr)"])[0]
    print(f"[NEG PASS] {name}: rejected (exit={res.returncode}) -> {first_err}")

# Control 1: Trailing garbage token after valid witness
p1 = tmp / "neg_trailing.txt"
p1.write_text("\n".join(w_bin) + "\nINVALID_TRAILING_TOKEN\n")
expect_reject("trailing_garbage", p1)

# Control 2: Understated header supplement count (1352 instead of 1353, all rows kept)
p2 = tmp / "neg_understated_count.txt"
lines2 = list(w_bin)
hdr = lines2[0].split()
hdr[-1] = str(int(hdr[-1]) - 1)
lines2[0] = " ".join(hdr)
p2.write_text("\n".join(lines2) + "\n")
expect_reject("understated_header_count", p2)

# Control 3: Alphabet corruption (digit '2' in GF(2) witness)
p3 = tmp / "neg_alphabet.txt"
lines3 = list(w_bin)
lines3[17] = "2" + lines3[17][1:]
p3.write_text("\n".join(lines3) + "\n")
expect_reject("alphabet_corruption_gf2", p3)

# Control 4: Distance violation (duplicate / near-duplicate supplement codeword)
p4 = tmp / "neg_distance.txt"
lines4 = list(w_bin)
lines4[18] = lines4[17]
p4.write_text("\n".join(lines4) + "\n")
expect_reject("duplicate_distance_violation", p4)

# Control 5: Rank drop (zeroed row in supplement)
p5 = tmp / "neg_rank_drop.txt"
lines5 = list(w_bin)
rows5 = lines5[17].split()
rows5[0] = "0" * len(rows5[0])
lines5[17] = " ".join(rows5)
p5.write_text("\n".join(lines5) + "\n")
expect_reject("rank_drop_zero_row", p5)

# Control 6: Cross-distance projection rank violation (left-projection rank > k - d/2)
p6 = tmp / "neg_cross_proj.txt"
lines6 = list(w_bin)
rows6 = lines6[17].split()
# Set distinct first two columns in rows 0 and 1 so left-projection rank >= 2 > 1
rows6[0] = "1000" + rows6[0][4:]
rows6[1] = "0100" + rows6[1][4:]
lines6[17] = " ".join(rows6)
p6.write_text("\n".join(lines6) + "\n")
expect_reject("cross_projection_violation", p6)

# Control 7: MRD basis corruption (zeroed first basis matrix)
p7 = tmp / "neg_mrd_zero.txt"
lines7 = list(w_bin)
rows7 = lines7[1].split()
lines7[1] = " ".join("0" * len(r) for r in rows7)
p7.write_text("\n".join(lines7) + "\n")
expect_reject("mrd_basis_corruption", p7)

# Control 8: Expected size mismatch via --expect-size
expect_reject("expect_size_mismatch", Path(sys.argv[2]), ["--expect-size", "66890"])

# Control 9: Ternary alphabet corruption (digit '3' in GF(3) witness)
p9 = tmp / "neg_ternary_alphabet.txt"
lines9 = list(w_ter)
lines9[16] = "3" + lines9[16][1:]
p9.write_text("\n".join(lines9) + "\n")
expect_reject("alphabet_corruption_gf3", p9)

# Control 10: Distinct-pair distance violation (d_S = 4 < 6; share 2 basis rows of supp 0)
p10 = tmp / "neg_distinct_pair_dist.txt"
lines10 = list(w_bin)
rows0 = lines10[17].split()
rows1 = lines10[18].split()
# Construct a distinct rank-4 supplement with left-proj rank 1 sharing rows0[0] and rows0[1]
mut_rows = [rows0[0], rows0[1], rows1[0], rows0[3]]
if mut_rows == rows0:
    mut_rows[2] = rows1[1]
lines10[18] = " ".join(mut_rows)
p10.write_text("\n".join(lines10) + "\n")
expect_reject("distinct_pair_distance_violation", p10)

# Control 11: Trailing garbage on CDC_EXPLICIT format
p11 = tmp / "neg_explicit_trailing.txt"
p11.write_text(
    "CDC_EXPLICIT 2 8 6 4 2\n"
    "10000000 01000000 00100000 00010000\n"
    "00001000 00000100 00000010 00000001\n"
    "EXTRA_TOKEN\n"
)
expect_reject("explicit_trailing_garbage", p11)

print("All 11 hostile negative controls cleanly REJECTED.")
PY

echo ""
echo "ALL VERIFICATION CHECKS PASSED."
