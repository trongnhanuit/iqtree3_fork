#!/bin/bash
# Test driver for the --analytical-gradients work.
#
# Usage:
#   test_scripts/ag/run_ag_tests.sh <iqtree_binary> [out_dir] [--suite gradcheck|oracle|threads|quality|robust|joint|all] [-j N] [--full]
#
# Suites:
#   gradcheck  --ag-gradient-check-only on a fixed set of models; PASS = exit 0
#              (every analytic entry within tolerance of its reference, and the
#              per-edge likelihood self-check passes)
#   oracle     AliSim-simulated small datasets; IQ-TREE's raw gradient dump is
#              compared with the independent NumPy oracle (oracle.py), including
#              the oracle self-test that must fail on a perturbed gradient
#   threads    the same model at -nt 1 and -nt 4 must give equal analytic gradients
#              (relative 1e-9); also documents that lnL agrees
#   quality    the live optimiser: the same command with the flag off and on; the
#              final log-likelihood with the flag must be >= the default's minus a
#              tolerance (times are reported); -Q must use the new path per
#              partition, -p and -q the per-partition model step, on a fixed tree
#              and inside a tree search; a simulated
#              two-profile mixture must be recovered within absolute tolerances,
#              and warm, cold and multi-start must reach the same optimum on it;
#              built-in UDM64/UDM128 up to K=128; --ag-udm-name above that, used if valid, else error
#   robust     integration behaviour: abort/resume from the checkpoint, checkpoint
#              cross-compatibility with the default path, ModelFinder, PMSF's
#              site-specific pass, +I+G restarts, fault injection, concurrent
#              partitions at 4 threads, --ag-em-repeat passes, the per-partition
#              model step under -p/-q (gradient check, missing root taxon, the -q
#              stop, small models, rates alone, threads, a tree search)
#   joint      -S --model-joint with a linked profile mixture (mixture_maker): the run
#              completes, the per-partition step leaves the linked model alone, and
#              every partition ends with the same linked model; under -p and -q the
#              analytic linked step runs on a fixed tree and falls back otherwise
#
# Cases run in parallel, at most N processes at a time (default: half the cores).
# Exit code 0 = all cases passed, 1 = a failure, 2 = usage.

set -u

BIN="${1:-}"
OUT_DIR="${2:-ag_test_out}"
SUITE="all"
MAXJOBS=0
FULL=0
argv=("$@")
for ((k=0; k<${#argv[@]}; k++)); do
    case "${argv[$k]}" in
        --suite) SUITE="${argv[$((k+1))]:-all}" ;;
        -j) MAXJOBS="${argv[$((k+1))]:-0}" ;;
        --full) FULL=1 ;;
    esac
done
if [ -z "$BIN" ] || [ ! -x "$BIN" ]; then
    echo "usage: $0 <iqtree_binary> [out_dir] [--suite gradcheck|oracle|threads|quality|robust|joint|all] [-j N] [--full]" >&2
    exit 2
fi
NCPU=$( (nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 2) )
if [ "$MAXJOBS" -le 0 ]; then
    MAXJOBS=$(( NCPU / 2 )); [ "$MAXJOBS" -lt 1 ] && MAXJOBS=1
fi
BIN=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
EX="$ROOT/example"
WD="$ROOT/test_scripts/test_data"
SEED=1
mkdir -p "$OUT_DIR"; OUT_DIR=$(cd "$OUT_DIR" && pwd)
REP="$OUT_DIR/report"; mkdir -p "$REP"; rm -f "$REP"/*

# ---- gradcheck cases: "<id>|<iqtree arguments>" (check runs at the initial point) ----
GRAD=(
  "g_dna_gtr_g4|-s $EX/example.phy -m GTR+F+G4 -te $HERE/data/example_gtr_g.nwk"
  "g_dna_gtr_fo_r4|-s $EX/example.phy -m GTR+FO+R4 -te $HERE/data/example_gtr_g.nwk"
  "g_dna_gtr_i_g4|-s $EX/example.phy -m GTR+F+I+G4 -te $HERE/data/example_gtr_g.nwk"
  "g_dna_hky_f|-s $EX/example.phy -m HKY{2.0}+F -te $HERE/data/example_gtr_g.nwk"
  "g_dna_jc|-s $EX/example.phy -m JC -te $HERE/data/example_gtr_g.nwk"
  "g_dna_f81|-s $EX/example.phy -m F81+F -te $HERE/data/example_gtr_g.nwk"
  "g_aa_lg_f2_g4|-s $EX/aa_example.phy -m LG+F2+G4 -te $HERE/data/aa_example_lg.nwk"
  "g_aa_lg_c10_r4|-s $WD/turtle_aa.fasta -m LG+C10+R4"
  "g_aa_mix_unlinked|-s $EX/aa_example.phy -m MIX{LG+FO,WAG+FO}+G4 -te $HERE/data/aa_example_lg.nwk"
  "g_dna_safe_r4|-s $EX/example.phy -m GTR+F+R4 -safe -te $HERE/data/example_gtr_g.nwk"
  "g_aa_safe_c10|-s $WD/turtle_aa.fasta -m LG+C10+G4 -safe"
  "g_dna_gtr_fo_r4_i|-s $EX/example.phy -m GTR+FO+R4+I -te $HERE/data/example_gtr_g.nwk"
  "g_dna_link_mix|-s $EX/example.phy -m MIX{GTR+FO,GTR+FO}+G4 --link-exchange-rates -te $HERE/data/example_gtr_g.nwk"
  "g_aa_gtr20_link|-s $EX/aa_example.phy -m GTR20+F2+R2 --gtr20-model LG -te $HERE/data/aa_example_lg.nwk"
  "g_aa_lg_f10|-s $EX/aa_example.phy -m LG+F10 -te $HERE/data/aa_example_lg.nwk"
  "g_dna_legacy_eigen|-s $EX/example.phy -m GTR+FO+G4 --eigen -te $HERE/data/example_gtr_g.nwk"
  "g_selftest|-s $EX/example.phy -m GTR+FO+R3+I -te $HERE/data/example_gtr_g.nwk --ag-selftest"
)

# ---- oracle cases: "<id>|<alisim model>|<newick>|<iqtree model>" ----
ORACLE=(
  "o_dna_gtr_g4|GTR{1.5,3,0.8,1.2,2.5}+F{0.3,0.2,0.2,0.3}+G4{0.7}|(A:0.1,B:0.2,(C:0.15,D:0.05):0.1);|GTR+F+G4"
  "o_dna_hky_i_g4|HKY{2.5}+F{0.35,0.15,0.2,0.3}+I{0.2}+G4{0.5}|(A:0.05,B:0.3,(C:0.1,D:0.25):0.15);|HKY+F+I+G4"
  "o_aa_lg_g4|LG+G4{0.8}|(A:0.2,(B:0.1,C:0.3):0.1,D:0.15);|LG+G4"
  "o_dna_5tax_r3|GTR{1,2,1,1,3}+F{0.25,0.25,0.25,0.25}+R3{0.3,0.2,0.4,0.8,0.3,2.0}|((A:0.1,B:0.2):0.05,(C:0.15,D:0.05):0.1,E:0.3);|GTR+F+R3"
)

# ---- quality cases: "<id>|<tolerance>|<iqtree arguments>" (run with the flag off and on) ----
QUALITY=(
  "q_dna_gtrfo_g4_search|0.1|-s $EX/example.phy -m GTR+FO+G4"
  "q_dna_gtr_i_g4_search|0.1|-s $EX/example.phy -m GTR+F+I+G4"
  "q_aa_lg_f2_g4_te|0.1|-s $EX/aa_example.phy -m LG+F2+G4 -te $HERE/data/aa_example_lg.nwk"
  "q_dna_mix_link_te|0.1|-s $EX/example.phy -m MIX{GTR+FO,GTR+FO}+G4 --link-exchange-rates -te $HERE/data/example_gtr_g.nwk"
  "q_aa_lg_f2_r2_stoprule|0.1|-s $EX/aa_example.phy -m LG+F2+R2 -te $HERE/data/aa_example_lg.nwk --ag-em-stop-axes W,R,F --ag-em-stop-frac 0.001"
  "q_p_aa_fo_r3_fixed|0.1|-s $WD/turtle_aa.fasta -p $WD/turtle_aa.nex -m LG+FO+R3 -n 0"
  "q_q_aa_fo_g4_fixed|0.1|-s $WD/turtle_aa.fasta -q $WD/turtle_aa.nex -m LG+FO+G4 -n 0"
  "q_q_aa_fo_ig4_fixed|0.1|-s $WD/turtle_aa.fasta -q $WD/turtle_aa.nex -m LG+FO+I+G4 -n 0"
  "q_p_aa_fo_g4_search|0.1|-s $WD/turtle_aa.fasta -p $WD/turtle_aa.nex -m LG+FO+G4"
)
QUALITY_FULL=(
  "q_p_aa_gtr20_fixed|0.1|-s $WD/turtle_aa.fasta -p $WD/turtle_aa.nex -m GTR20+FO+G4 -n 0"
  "q_p_aa_fo_r3_search|0.1|-s $WD/turtle_aa.fasta -p $WD/turtle_aa.nex -m LG+FO+R3"
  "q_aa_lg_f4_r4_search|0.1|-s $WD/turtle_aa.fasta -m LG+F4+R4"
  "q_aa_lg_c10_r4_search|0.1|-s $WD/turtle_aa.fasta -m LG+C10+R4"
)
[ "$FULL" = "1" ] && QUALITY+=("${QUALITY_FULL[@]}")

# Sanitizer mode (AG_SANITIZER=1, binary built with -fsanitize=address,undefined and
# UBSAN_OPTIONS=halt_on_error=0): IQ-TREE's existing code has UBSan findings of its
# own (e.g. an uninitialised bool read in ModelMarkov's constructor), so a case fails
# only on (a) any AddressSanitizer report, (b) an undefined-behaviour report whose
# location is in the new files, or (c) a failed gradient check. Other reports are
# listed as pre-existing and ignored.
SAN_NEW_FILES='phylogradient|gradientoptimizer|modelparammap'

run_grad() {   # id args -> report/<id>.txt, marker FAIL
    local id="$1" args="$2" dir="$OUT_DIR/$1"
    mkdir -p "$dir"
    # shellcheck disable=SC2086
    ( cd "$dir" && "$BIN" $args -nt 1 -seed $SEED --prefix "$id" -redo --analytical-gradients --ag-gradient-check-only > "$id.stdout" 2>&1 )
    local rc=$?
    { echo "== $id (exit $rc)"; grep -E "^AG:|GRADCHECK|SELFTEST" "$dir/$id.stdout"; } > "$REP/$id.txt"
    if [ "${AG_SANITIZER:-0}" = "1" ]; then
        local asan ubsan_new ubsan_old
        asan=$(grep -c "ERROR: AddressSanitizer" "$dir/$id.stdout")
        ubsan_new=$(grep -E "runtime error" "$dir/$id.stdout" | grep -c -E "$SAN_NEW_FILES")
        ubsan_old=$(grep -E "runtime error" "$dir/$id.stdout" | grep -v -c -E "$SAN_NEW_FILES")
        echo "  sanitizer: asan_reports=$asan ubsan_in_new_files=$ubsan_new ubsan_pre_existing=$ubsan_old" >> "$REP/$id.txt"
        if [ "$asan" != "0" ] || [ "$ubsan_new" != "0" ]; then
            touch "$REP/$id.FAIL"
            grep -E "ERROR: AddressSanitizer|runtime error" "$dir/$id.stdout" | grep -E "AddressSanitizer|$SAN_NEW_FILES" | head -3 >> "$REP/$id.txt"
        fi
        # the gradient check itself must still pass (GRADCHECK line with n_fail=0)
        grep -q "GRADCHECK.* n_fail=0 .*edge_lnl_check=PASS.*identities=PASS" "$dir/$id.stdout" || touch "$REP/$id.FAIL"
        grep -q "SELFTEST.*FAIL" "$dir/$id.stdout" && touch "$REP/$id.FAIL"
        return
    fi
    [ "$rc" = "0" ] || { touch "$REP/$id.FAIL"; grep -E "ERROR|FAIL" "$dir/$id.stdout" | head -3 >> "$REP/$id.txt"; }
}

run_oracle() {   # id alisim_model newick iqtree_model
    local id="$1" amodel="$2" nwk="$3" imodel="$4" dir="$OUT_DIR/$1" rc=0
    mkdir -p "$dir"
    (
        cd "$dir" || exit 1
        echo "$nwk" > tree.nwk
        "$BIN" --alisim sim -t tree.nwk -m "$amodel" --length 400 -seed 7 -redo -quiet > alisim.stdout 2>&1 || { echo "  alisim failed"; exit 1; }
        "$BIN" -s sim.phy -m "$imodel" -te tree.nwk -nt 1 -seed $SEED --prefix "$id" -redo --analytical-gradients --ag-gradient-check-only --ag-dump-gradient > "$id.stdout" 2>&1
        rc=$?
        grep -E "^AG:|GRADCHECK" "$id.stdout"
        [ "$rc" = "0" ] || { echo "  iqtree gradient check failed (exit $rc)"; exit 1; }
        python3 "$HERE/oracle.py" sim.phy "$id.aggrad.tsv" --tol 1e-6 > oracle.txt 2>&1 || { echo "  oracle FAILED:"; tail -4 oracle.txt; exit 1; }
        tail -1 oracle.txt
        python3 "$HERE/oracle.py" sim.phy "$id.aggrad.tsv" --selftest > selftest.txt 2>&1 || { echo "  oracle self-test did not detect a perturbed gradient"; exit 1; }
        echo "  oracle self-test: perturbed gradient detected"
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    sed -i.bak "1i\\
== $id (exit $rc)" "$REP/$id.txt" 2>/dev/null || { (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"; }
    rm -f "$REP/$id.txt.bak"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

run_threads() {   # compare analytic columns at -nt 1 vs -nt 4
    local id="t_threads"
    local dir="$OUT_DIR/$id" rc=0
    mkdir -p "$dir"
    (
        cd "$dir" || exit 1
        for nt in 1 4; do
            "$BIN" -s "$EX/aa_example.phy" -m LG+F2+G4 -te "$HERE/data/aa_example_lg.nwk" -nt $nt -seed $SEED --prefix "nt$nt" -redo --analytical-gradients --ag-gradient-check-only > "nt$nt.stdout" 2>&1 || { echo "  run at -nt $nt failed"; exit 1; }
        done
        python3 - <<'PY' || exit 1
import math
def load(f):
    rows = [l.rstrip("\n").split("\t") for l in open(f)][1:]
    return {r[3]: (float(r[4]), float(r[5])) for r in rows}
a, b = load("nt1.gradcheck.tsv"), load("nt4.gradcheck.tsv")
gmax = max(abs(v[1]) for v in a.values())
worst = 0.0
for k in a:
    ga, gb = a[k][1], b[k][1]
    worst = max(worst, abs(ga-gb)/max(abs(ga), abs(gb), 1e-6*gmax))
print("  -nt 1 vs -nt 4: %d gradient entries, max rel diff %.2e -> %s" % (len(a), worst, "PASS" if worst <= 1e-9 else "FAIL"))
raise SystemExit(0 if worst <= 1e-9 else 1)
PY
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

run_quality() {   # id tol args: flag off vs flag on, same binary
    local id="$1" tol="$2" args="$3" dir="$OUT_DIR/$1" rc=0
    mkdir -p "$dir"
    (
        cd "$dir" || exit 1
        local t0 t1 t2 old new
        t0=$(date +%s)
        if [ "${AG_SANITIZER:-0}" = "1" ]; then
            # sanitizer mode exercises the new code only: the flag-off run is the
            # default path, which the sanitizer job does not need and which is slow
            # under ASan; the flag-on run must finish without a report in new files
            # shellcheck disable=SC2086
            "$BIN" $args -nt 1 -seed $SEED --prefix on -redo --analytical-gradients --ag-stats > on.stdout 2>&1 || { echo "  flag-on run failed"; exit 1; }
            local asan ubsan_new
            asan=$(grep -c "ERROR: AddressSanitizer" on.stdout)
            ubsan_new=$(grep -E "runtime error" on.stdout | grep -c -E "$SAN_NEW_FILES")
            echo "  sanitizer: asan_reports=$asan ubsan_in_new_files=$ubsan_new"
            [ "$asan" = "0" ] && [ "$ubsan_new" = "0" ] || exit 1
            grep -c "AG stats" on.stdout | sed 's/^/  AG stats lines: /'
            exit 0
        fi
        # shellcheck disable=SC2086
        "$BIN" $args -nt 1 -seed $SEED --prefix off -redo > off.stdout 2>&1 || { echo "  flag-off run failed"; exit 1; }
        t1=$(date +%s)
        # shellcheck disable=SC2086
        "$BIN" $args -nt 1 -seed $SEED --prefix on -redo --analytical-gradients --ag-stats > on.stdout 2>&1 || { echo "  flag-on run failed"; exit 1; }
        t2=$(date +%s)
        old=$(grep -m1 "^Log-likelihood of the tree" off.iqtree | grep -Eo '[-]?[0-9]+\.[0-9]+' | head -1)
        new=$(grep -m1 "^Log-likelihood of the tree" on.iqtree | grep -Eo '[-]?[0-9]+\.[0-9]+' | head -1)
        grep -c "AG stats" on.stdout | sed 's/^/  AG stats lines: /'
        echo "  logl flag-off=$old flag-on=$new  time flag-off=$((t1-t0))s flag-on=$((t2-t1))s"
        awk -v a="$old" -v b="$new" -v tol="$tol" 'BEGIN { if (b >= a - tol) { print "  quality: PASS"; exit 0 } else { print "  quality: FAIL (flag-on worse than flag-off by more than " tol ")"; exit 1 } }'
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

run_recovery() {   # simulated two-profile mixture: weights and profiles must be recovered (absolute tolerance)
    local id="q_recovery"
    local dir="$OUT_DIR/$id" rc=0
    mkdir -p "$dir"
    (
        cd "$dir" || exit 1
        if [ "${AG_SANITIZER:-0}" = "1" ]; then
            # AliSim has a pre-existing AddressSanitizer report of its own
            # (new-delete-type-mismatch), so the simulation cannot run under the
            # sanitizer binary; the optimiser itself is covered by the other cases
            echo "  skipped in sanitizer mode (AliSim is not sanitizer-clean)"; exit 0
        fi
        P1="0.18/0.1/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.02/0.02/0.02/0.02/0.02/0.02"
        P2="0.02/0.02/0.02/0.02/0.02/0.02/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.1/0.18"
        echo "(((A:0.08,B:0.12):0.05,(C:0.1,D:0.07):0.06):0.04,((E:0.09,F:0.11):0.05,(G:0.06,H:0.13):0.07):0.03);" > t.nwk
        "$BIN" --alisim sim -t t.nwk -m "MIX{LG+F{$P1}:1:0.3,LG+F{$P2}:1:0.7}+G4{0.8}" --length 1500 -seed 11 -redo -quiet > alisim.stdout 2>&1 || { echo "  alisim failed"; exit 1; }
        "$BIN" -s sim.phy -m "MIX{LG+FO,LG+FO}+G4" -te t.nwk -nt 1 -seed $SEED --prefix on -redo --analytical-gradients --ag-stats > on.stdout 2>&1 || { echo "  flag-on run failed"; exit 1; }
        grep "AG stats" on.stdout | head -1
        python3 - "$P1" "$P2" <<'PY' || exit 1
import sys, re, itertools, math
p1 = [float(x) for x in sys.argv[1].split("/")]; p2 = [float(x) for x in sys.argv[2].split("/")]
truth = [(0.3, p1), (0.7, p2)]
rows = []
for l in open("on.iqtree"):
    m = re.match(r"\s*\d+\s+\S+\s+([0-9.]+)\s+([0-9.]+)\s+\S+FO\{([^}]*)\}", l)
    if m:
        rows.append((float(m.group(2)), [float(x) for x in m.group(3).split(",")]))
if len(rows) != 2:
    print("  could not parse two components from on.iqtree"); sys.exit(1)
best = None
for perm in itertools.permutations(range(2)):
    dw = max(abs(rows[perm[i]][0] - truth[i][0]) for i in range(2))
    rmse = max(math.sqrt(sum((a - b) ** 2 for a, b in zip(rows[perm[i]][1], truth[i][1])) / 20) for i in range(2))
    if best is None or dw + rmse < best[0] + best[1]:
        best = (dw, rmse)
print("  recovery: max |weight error| = %.3f (tol 0.08), max profile RMSE = %.4f (tol 0.02)" % best)
sys.exit(0 if best[0] <= 0.08 and best[1] <= 0.02 else 1)
PY
        if [ "$FULL" = "1" ]; then
            "$BIN" -s sim.phy -m "MIX{LG+FO,LG+FO}+G4" -te t.nwk -nt 1 -seed $SEED --prefix off -redo > off.stdout 2>&1 || { echo "  flag-off run failed"; exit 1; }
            old=$(grep -m1 "^Log-likelihood of the tree" off.iqtree | grep -Eo '[-]?[0-9]+\.[0-9]+' | head -1)
            new=$(grep -m1 "^Log-likelihood of the tree" on.iqtree | grep -Eo '[-]?[0-9]+\.[0-9]+' | head -1)
            echo "  logl flag-off=$old flag-on=$new"
            awk -v a="$old" -v b="$new" 'BEGIN { exit (b >= a - 0.1) ? 0 : 1 }' || { echo "  flag-on worse than flag-off"; exit 1; }
        fi
        echo "  recovery: PASS"
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

run_starts() {   # warm (default), cold and multi-start must reach the same optimum on the simulated mixture
    local id="q_starts"
    local dir="$OUT_DIR/$id" rc=0
    mkdir -p "$dir"
    (
        cd "$dir" || exit 1
        if [ "${AG_SANITIZER:-0}" = "1" ]; then echo "  skipped in sanitizer mode (AliSim is not sanitizer-clean)"; exit 0; fi
        P1="0.18/0.1/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.02/0.02/0.02/0.02/0.02/0.02"
        P2="0.02/0.02/0.02/0.02/0.02/0.02/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.05/0.1/0.18"
        echo "(((A:0.08,B:0.12):0.05,(C:0.1,D:0.07):0.06):0.04,((E:0.09,F:0.11):0.05,(G:0.06,H:0.13):0.07):0.03);" > t.nwk
        "$BIN" --alisim sim -t t.nwk -m "MIX{LG+F{$P1}:1:0.3,LG+F{$P2}:1:0.7}+G4{0.8}" --length 1500 -seed 11 -redo -quiet > alisim.stdout 2>&1 || { echo "  alisim failed"; exit 1; }
        for v in "warm|--ag-start warm --ag-multistart 0" "cold|--ag-start cold --ag-multistart 0" "multi|--ag-multistart 20"; do
            name="${v%%|*}"; opts="${v#*|}"
            # shellcheck disable=SC2086
            "$BIN" -s sim.phy -m "MIX{LG+FO,LG+FO}+G4" -te t.nwk -nt 1 -seed $SEED --prefix $name -redo --analytical-gradients --ag-stats $opts > $name.stdout 2>&1 || { echo "  $name run failed"; exit 1; }
            grep -E "AG: (cold|multi)" $name.stdout | head -2
            echo "  $name: $(grep -m1 "^Log-likelihood of the tree" $name.iqtree | cut -d" " -f1-5) $(grep "AG stats" $name.stdout | head -1 | grep -o "likelihood_evaluations=[0-9]*")"
        done
        python3 - <<'PY' || exit 1
import re
v = {}
for n in ("warm", "cold", "multi"):
    v[n] = float(re.search(r"tree: (-?[0-9.]+)", open(n + ".iqtree").read()).group(1))
best = max(v.values())
worst = min(v.values())
print("  starts: spread %.3f (tol 0.5)" % (best - worst))
raise SystemExit(0 if best - worst <= 0.5 else 1)
PY
        echo "  starts: PASS"
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

run_partitions() {   # -Q: the new path per partition; -p/-q: the model step, in a search and on a fixed tree
    local id="q_partitions"
    local dir="$OUT_DIR/$id" rc=0
    mkdir -p "$dir"
    (
        cd "$dir" || exit 1
        "$BIN" -s "$WD/turtle_aa.fasta" -Q "$WD/turtle_aa.nex" -m LG+F+G4 -nt 1 -seed $SEED --prefix q -redo --analytical-gradients --ag-stats > q.stdout 2>&1 || { echo "  -Q run failed"; exit 1; }
        n=$(grep -c "AG stats" q.stdout)
        echo "  -Q: $n per-partition AG stats lines"
        [ "$n" -ge 2 ] || { echo "  -Q did not use the analytic path"; exit 1; }
        "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+FO+G4 -nt 1 -seed $SEED --prefix p -redo --analytical-gradients --ag-stats > p.stdout 2>&1 || { echo "  -p search failed"; exit 1; }
        ! grep -q "not applicable" p.stdout || { echo "  -p search printed a fallback warning"; exit 1; }
        n=$(sed -n '/INITIALIZING CANDIDATE TREE SET/,/FINALIZING TREE SEARCH/p' p.stdout | grep -c "AG stats")
        [ "$n" -ge 1 ] && [ "$(grep -c "AG stats" p.stdout)" -ge 6 ] || { echo "  -p search: the model step did not run inside the search"; exit 1; }
        echo "  -p search: $(grep -c "AG stats" p.stdout) per-partition AG stats lines, $n inside the search"
        for pt in -p -q; do
            "$BIN" -s "$WD/turtle_aa.fasta" $pt "$WD/turtle_aa.nex" -m LG+FO+G4 -n 0 -nt 1 -seed $SEED --prefix fix${pt#-} -redo --analytical-gradients --ag-stats > fix${pt#-}.stdout 2>&1 || { echo "  $pt fixed-tree run failed"; exit 1; }
            n=$(grep -c "AG stats" fix${pt#-}.stdout)
            [ "$n" -ge 3 ] || { echo "  $pt on a fixed tree did not use the analytic model step"; exit 1; }
            ! grep -q "not applicable" fix${pt#-}.stdout || { echo "  $pt on a fixed tree printed a fallback warning"; exit 1; }
            echo "  $pt on a fixed tree: $n per-partition AG stats lines"
        done
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

run_udm_start() {   # protein warm start: UDM64/UDM128 up to K=128 (name ignored); above, no name jitters, a valid name is used, an insufficient one errors
    local id="q_udm_start"
    local dir="$OUT_DIR/$id" rc=0
    mkdir -p "$dir"
    local FIX="$HERE/data/synthetic_udm_fixture.nex"   # synthetic, made-up profiles: no third-party data
    (
        cd "$dir" || exit 1
        local ARGS="-s $EX/aa_example.phy -te $HERE/data/aa_example_lg.nwk -nt 1 -seed $SEED --analytical-gradients --ag-abort-after init --ag-warm-select index -redo"
        # shellcheck disable=SC2086
        "$BIN" $ARGS -m LG+F62 --prefix udm64 > udm64.stdout 2>&1
        grep -q "AG: 62 identical starting profiles; symmetry broken with UDM64 profiles" udm64.stdout || { echo "  K=62 did not use UDM64"; exit 1; }
        echo "  K=62: built-in UDM64 used, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS -m LG+F70 -mdef "$FIX" --ag-udm-name TESTUDM --prefix udm128 > udm128.stdout 2>&1
        grep -q "AG: 70 identical starting profiles; symmetry broken with UDM128 profiles" udm128.stdout || { echo "  K=70 did not use UDM128"; exit 1; }
        grep -q "AG: --ag-udm-name TESTUDM ignored: 70 classes use the built-in UDM128 profiles" udm128.stdout || { echo "  the ignored name was not reported"; exit 1; }
        echo "  K=70 with --ag-udm-name: built-in UDM128 used, name ignored with a warning, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS -m LG+F130 --prefix noname > noname.stdout 2>&1
        grep -q "classes exceed UDM128; jittering" noname.stdout || { echo "  no-name run did not warn about K>128"; exit 1; }
        grep -q "AG: 130 identical starting profiles; symmetry broken with log-normal jitter" noname.stdout || { echo "  no-name run did not fall back to jitter"; exit 1; }
        echo "  no --ag-udm-name (K=130): warned and jittered, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS -m LG+F130 -mdef "$FIX" --ag-udm-name TESTUDM --prefix okname > okname.stdout 2>&1
        grep -q 'AG: 130 identical starting profiles; symmetry broken with "TESTUDM" profiles (--ag-udm-name)' okname.stdout || { echo "  a valid --ag-udm-name was not used"; exit 1; }
        echo "  --ag-udm-name TESTUDM (K=130, exact fit): used, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS -m LG+F140 -mdef "$FIX" --ag-udm-name TESTUDM --prefix badname > badname.stdout 2>&1
        local rc2=$?
        [ "$rc2" != "0" ] || { echo "  an insufficient --ag-udm-name should have failed but exited 0"; exit 1; }
        grep -q "does not define 140 frequency profiles" badname.stdout || { echo "  the expected error message was not printed"; exit 1; }
        echo "  --ag-udm-name TESTUDM (K=140, fixture has only 130): errored, PASS"
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

run_warm_select() {   # --ag-warm-select index|weight|sample: first-K, top-K-by-weight, or a weighted draw
    local id="q_warm_select"
    local dir="$OUT_DIR/$id" rc=0
    mkdir -p "$dir"
    local FIX="$HERE/data/synthetic_udm_fixture.nex"
    (
        cd "$dir" || exit 1
        local ARGS="-s $EX/example.phy -m MIX{GTR+FO,GTR+FO}+G4 -te $HERE/data/example_gtr_g.nwk -mdef $FIX -nt 1 -seed $SEED --analytical-gradients --ag-abort-after init -redo --ag-udm-name TESTUDMW"
        # shellcheck disable=SC2086
        "$BIN" $ARGS --ag-warm-select weight --prefix w > w.stdout 2>&1
        grep -q "top by weight" w.stdout || { echo "  weight mode did not report as such"; exit 1; }
        zcat w.ckp.gz | grep -oE "state_freq: 0\.7, 0\.1, 0\.1, 0\.1|state_freq: 0\.1, 0\.1, 0\.1, 0\.7" | wc -l | grep -q 1 \
            || { echo "  weight mode did not pick the two highest-weighted profiles (C0001, C0003)"; exit 1; }
        echo "  weight mode: picked the two highest-weighted profiles, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS --ag-warm-select index --prefix i > i.stdout 2>&1
        ! grep -q "top by weight" i.stdout || { echo "  index mode reported weight selection"; exit 1; }
        zcat i.ckp.gz | grep -oE "state_freq: 0\.7, 0\.1, 0\.1, 0\.1|state_freq: 0\.1, 0\.7, 0\.1, 0\.1" | wc -l | grep -q 2 \
            || { echo "  index mode did not pick the first two profiles by declared order"; exit 1; }
        echo "  index mode: first-by-order, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS --ag-udm-name TESTUDMNOWT --ag-warm-select weight --prefix e > e.stdout 2>&1
        [ "$?" != "0" ] || { echo "  a composite with no published weights should have failed but exited 0"; exit 1; }
        grep -q "does not publish a weighted composite entry" e.stdout || { echo "  the expected error message was not printed"; exit 1; }
        echo "  no published weights: errored rather than defaulting silently, PASS"
        # sample mode: K=2 distinct profiles drawn without replacement, weighted by publication weight
        # shellcheck disable=SC2086
        "$BIN" $ARGS --ag-warm-select sample --prefix s1 > s1.stdout 2>&1
        grep -q "sampled by weight" s1.stdout || { echo "  sample mode did not report as such"; exit 1; }
        local picks; picks=$(zcat s1.ckp.gz | grep -oE "state_freq: 0\.7, 0\.1, 0\.1, 0\.1|state_freq: 0\.1, 0\.7, 0\.1, 0\.1|state_freq: 0\.1, 0\.1, 0\.7, 0\.1|state_freq: 0\.1, 0\.1, 0\.1, 0\.7")
        [ "$(echo "$picks" | wc -l)" = "2" ] || { echo "  sample mode did not pick exactly 2 profiles"; exit 1; }
        [ "$(echo "$picks" | sort -u | wc -l)" = "2" ] || { echo "  sample mode picked the same profile twice"; exit 1; }
        echo "  sample mode: 2 distinct profiles, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS --ag-warm-select sample --prefix s2 > s2.stdout 2>&1
        diff <(zcat s1.ckp.gz | grep "state_freq:") <(zcat s2.ckp.gz | grep "state_freq:") > /dev/null \
            || { echo "  sample mode was not reproducible under the same seed"; exit 1; }
        echo "  sample mode: reproducible under the same seed, PASS"
        # K == total published components: nothing to sample, sample coincides with weight
        local ARGS4="-s $EX/example.phy -m MIX{GTR+FO,GTR+FO,GTR+FO,GTR+FO}+G4 -te $HERE/data/example_gtr_g.nwk -mdef $FIX -nt 1 -seed $SEED --analytical-gradients --ag-abort-after init -redo --ag-udm-name TESTUDMW"
        # shellcheck disable=SC2086
        "$BIN" $ARGS4 --ag-warm-select weight --prefix w4 > w4.stdout 2>&1
        # shellcheck disable=SC2086
        "$BIN" $ARGS4 --ag-warm-select sample --prefix s4 > s4.stdout 2>&1
        diff <(zcat w4.ckp.gz | grep "state_freq:") <(zcat s4.ckp.gz | grep "state_freq:") > /dev/null \
            || { echo "  sample mode did not match weight mode when K equals the published total"; exit 1; }
        echo "  sample mode with K == total: matches weight mode, PASS"
        # shellcheck disable=SC2086
        "$BIN" $ARGS --ag-udm-name TESTUDMNOWT --ag-warm-select sample --prefix es > es.stdout 2>&1
        [ "$?" != "0" ] || { echo "  sample mode with no published weights should have failed but exited 0"; exit 1; }
        grep -q "does not publish a weighted composite entry" es.stdout || { echo "  the expected error message was not printed (sample mode)"; exit 1; }
        echo "  sample mode, no published weights: errored rather than defaulting silently, PASS"
    ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}

# ---- robust suite: integration behaviour of the live optimiser ----
robust_case() {   # id: runs the named check inside its own directory, marker FAIL on non-zero exit
    local id="$1"
    local dir="$OUT_DIR/$id" rc=0
    mkdir -p "$dir"
    ( cd "$dir" && robust_$id ) > "$REP/$id.txt" 2>&1
    rc=$?
    (echo "== $id (exit $rc)"; cat "$REP/$id.txt") > "$REP/$id.tmp" && mv "$REP/$id.tmp" "$REP/$id.txt"
    [ "$rc" = "0" ] || touch "$REP/$id.FAIL"
}
logl_of() { grep -m1 "^Log-likelihood of the tree" "$1" | grep -Eo '[-]?[0-9]+\.[0-9]+' | head -1; }
within() { awk -v a="$1" -v b="$2" -v tol="$3" 'BEGIN { d = a - b; if (d < 0) d = -d; exit (d <= tol) ? 0 : 1 }'; }

robust_x_abort_resume() {   # X1: abort after the start-point phase, resume from the checkpoint, same optimum
    local ARGS="-s $EX/aa_example.phy -m LG+F2+G4 -te $HERE/data/aa_example_lg.nwk -nt 1 -seed $SEED --analytical-gradients"
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix full -redo > full.stdout 2>&1 || { echo "  uninterrupted run failed"; return 1; }
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix part -redo --ag-abort-after init > part1.stdout 2>&1
    grep -q "checkpoint written, exiting" part1.stdout || { echo "  abort did not happen"; return 1; }
    [ -f part.ckp.gz ] || { echo "  no checkpoint written"; return 1; }
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix part > part2.stdout 2>&1 || { echo "  resumed run failed"; return 1; }
    local a b; a=$(logl_of full.iqtree); b=$(logl_of part.iqtree)
    echo "  uninterrupted=$a resumed=$b"
    # the report prints four decimals, so 1e-3 is the finest honest tolerance here
    within "$a" "$b" 1e-3 || { echo "  resumed optimum differs by more than 1e-3"; return 1; }
    echo "  abort/resume: PASS"
}

robust_x_ckp_crosscompat() {   # X11: a checkpoint written by either path is read by the other
    local ARGS="-s $EX/example.phy -m GTR+FO+G4 -te $HERE/data/example_gtr_g.nwk -nt 1 -seed $SEED"
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix a -redo --analytical-gradients > a1.stdout 2>&1 || return 1
    local a1; a1=$(logl_of a.iqtree)
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix a --undo > a2.stdout 2>&1 || { echo "  default path could not continue from the flagged checkpoint"; return 1; }
    grep -q "CHECKPOINT: Model parameters restored" a2.stdout || { echo "  model not restored from the flagged checkpoint"; return 1; }
    within "$a1" "$(logl_of a.iqtree)" 1e-3 || { echo "  logl changed after reading the flagged checkpoint"; return 1; }
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix b -redo > b1.stdout 2>&1 || return 1
    local b1; b1=$(logl_of b.iqtree)
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix b --undo --analytical-gradients > b2.stdout 2>&1 || { echo "  flagged path could not continue from the default checkpoint"; return 1; }
    grep -q "CHECKPOINT: Model parameters restored" b2.stdout || { echo "  model not restored from the default checkpoint"; return 1; }
    within "$b1" "$(logl_of b.iqtree)" 1e-3 || { echo "  logl changed after reading the default checkpoint"; return 1; }
    echo "  flagged->default $a1, default->flagged $b1: PASS"
}

robust_x_modelfinder() {   # X7: ModelFinder with the flag exits 0 and uses the analytic path for its candidates
    "$BIN" -s "$EX/example.phy" -m MF -mset GTR -mrate G,I+G -nt 1 -seed $SEED --prefix mf -redo --analytical-gradients --ag-stats > mf.stdout 2>&1 || { echo "  ModelFinder run failed"; return 1; }
    local n; n=$(grep -c "AG stats" mf.stdout)
    echo "  ModelFinder: $n analytic optimisations, best model $(grep -m1 "Best-fit model" mf.iqtree | cut -c1-60)"
    [ "$n" -ge 1 ] || { echo "  analytic path not used"; return 1; }
    echo "  modelfinder: PASS"
}

robust_x_pmsf() {   # X8: PMSF guide-tree fit uses the flag, the site-specific second pass falls back with a NOTE
    "$BIN" -s "$EX/aa_example.phy" -m LG+C10+G4 -ft "$HERE/data/aa_example_lg.nwk" -nt 1 -seed $SEED --prefix pmsf -redo --analytical-gradients --ag-stats > pmsf.stdout 2>&1 || { echo "  PMSF run failed"; return 1; }
    grep -q "not applicable (site-specific model)" pmsf.stdout || { echo "  no NOTE for the site-specific pass"; return 1; }
    [ "$(grep -c "AG stats" pmsf.stdout)" -ge 1 ] || { echo "  guide-tree pass did not use the analytic path"; return 1; }
    echo "  pmsf: PASS (guide-tree pass analytic, site-specific pass fell back)"
}

robust_x_gammai_restart() {   # X12: +I+G restarts (--opt-gamma-inv) with the flag exit 0
    "$BIN" -s "$EX/example.phy" -m GTR+F+I+G4 --opt-gamma-inv -te "$HERE/data/example_gtr_g.nwk" -nt 1 -seed $SEED --prefix gi -redo --analytical-gradients --ag-stats > gi.stdout 2>&1 || { echo "  run failed"; return 1; }
    "$BIN" -s "$EX/example.phy" -m GTR+F+I+G4 --opt-gamma-inv -te "$HERE/data/example_gtr_g.nwk" -nt 1 -seed $SEED --prefix gi0 -redo > gi0.stdout 2>&1 || return 1
    echo "  logl flag-off=$(logl_of gi0.iqtree) flag-on=$(logl_of gi.iqtree)"
    awk -v a="$(logl_of gi0.iqtree)" -v b="$(logl_of gi.iqtree)" 'BEGIN { exit (b >= a - 0.1) ? 0 : 1 }' || { echo "  flag-on worse"; return 1; }
    echo "  gamma-invar restarts: PASS"
}

robust_x_fault() {   # X14: an exception inside the outside pass leaves the tree reusable (fallback for that step)
    AG_TEST_FAULT_EDGE=3 "$BIN" -s "$EX/aa_example.phy" -m LG+F2+G4 -te "$HERE/data/aa_example_lg.nwk" -nt 1 -seed $SEED --prefix fault -redo --analytical-gradients --ag-stats > fault.stdout 2>&1 || { echo "  faulted run failed"; return 1; }
    grep -q "analytic gradient failed (AG_TEST_FAULT_EDGE" fault.stdout || { echo "  fault was not reported"; return 1; }
    "$BIN" -s "$EX/aa_example.phy" -m LG+F2+G4 -te "$HERE/data/aa_example_lg.nwk" -nt 1 -seed $SEED --prefix clean -redo --analytical-gradients > clean.stdout 2>&1 || return 1
    echo "  logl faulted=$(logl_of fault.iqtree) clean=$(logl_of clean.iqtree) $(grep -o "fd_fallbacks=[0-9]*" fault.stdout | head -1)"
    grep -q "fd_fallbacks=1 " fault.stdout || { echo "  expected exactly one fallback (the injected fault is one-shot)"; return 1; }
    within "$(logl_of fault.iqtree)" "$(logl_of clean.iqtree)" 0.5 || { echo "  faulted run ended far from the clean run"; return 1; }
    echo "  fault injection: PASS"
}

robust_x_threads_partitions() {   # X5: -Q at 4 threads (partitions enter the hook concurrently) is deterministic
    local i
    for i in 1 2; do
        "$BIN" -s "$WD/turtle_aa.fasta" -Q "$WD/turtle_aa.nex" -m LG+F+G4 -nt 4 -seed $SEED --prefix r$i -redo --analytical-gradients > r$i.stdout 2>&1 || { echo "  run $i failed"; return 1; }
    done
    echo "  logl run1=$(logl_of r1.iqtree) run2=$(logl_of r2.iqtree)"
    within "$(logl_of r1.iqtree)" "$(logl_of r2.iqtree)" 1e-3 || { echo "  runs differ"; return 1; }
    echo "  concurrent partitions: PASS"
}

robust_x_em_repeat() {   # --ag-em-repeat: the warm-up repeats its W,R,F pass, never loses lnL, reaches the single-pass optimum
    local ARGS="-s $EX/aa_example.phy -m LG+F2+R3 -te $HERE/data/aa_example_lg.nwk -nt 1 -seed $SEED --analytical-gradients --ag-stats"
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix one -redo > one.stdout 2>&1 || { echo "  single-pass run failed"; return 1; }
    # shellcheck disable=SC2086
    "$BIN" $ARGS --prefix rep -redo --ag-em-stop-frac 0.01 --ag-em-repeat 0.01 > rep.stdout 2>&1 || { echo "  repeat run failed"; return 1; }
    local p1 p2; p1=$(grep -m1 "AG stats" one.stdout | grep -Eo "em_passes=[0-9]+" | cut -d= -f2)
    p2=$(grep -m1 "AG stats" rep.stdout | grep -Eo "em_passes=[0-9]+" | cut -d= -f2)
    echo "  em_passes single=$p1 repeat=$p2"
    [ "$p1" = "1" ] || { echo "  the default did not make exactly one pass"; return 1; }
    [ "${p2:-0}" -ge 2 ] || { echo "  --ag-em-repeat made fewer than two passes"; return 1; }
    grep "EM warm-up log-likelihood" rep.stdout | awk '{ print $NF }' |
        awk 'NR > 1 && $1 < prev - 1e-6 { bad = 1 } { prev = $1 } END { exit bad }' || { echo "  a pass lost lnL"; return 1; }
    local a b; a=$(logl_of one.iqtree); b=$(logl_of rep.iqtree)
    echo "  single=$a repeat=$b"
    within "$a" "$b" 0.5 || { echo "  optima differ by more than 0.5"; return 1; }
    echo "  em repeat: PASS"
}

robust_x_edge_linked() {   # the per-partition model step under -p/-q on a fixed tree
    local r n g a f rc t
    # in-run gradient check next to the default +I+G step (-p); tolerance above the differences' rounding noise
    "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+FO+I+G4 -n 0 -nparam 4 -nt 1 -seed $SEED --prefix chk_p -redo \
        --analytical-gradients --ag-stats --ag-gradient-check 1e-3 > chk_p.stdout 2>&1 || { echo "  -p check run failed: $(grep -m1 -E "ERROR|Assertion" chk_p.stdout)"; return 1; }
    # the same under -q with the first taxon absent from the first partition (that tree lacks the root taxon)
    awk 'BEGIN { RS = ">"; d = sprintf("%172s", ""); gsub(/ /, "-", d) }
         NR > 1 { n = split($0, L, "\n"); s = ""; for (i = 2; i <= n; i++) s = s L[i]; if (NR == 2) s = d substr(s, 173); print ">" L[1] "\n" s }' \
        "$WD/turtle_aa.fasta" > miss.fasta
    "$BIN" -s miss.fasta -q "$WD/turtle_aa.nex" -m LG+FO+G4 -n 0 -nparam 4 -nt 1 -seed $SEED --prefix chk_q -redo \
        --analytical-gradients --ag-stats --ag-gradient-check 1e-3 > chk_q.stdout 2>&1 || { echo "  -q check run failed: $(grep -m1 -E "ERROR|Assertion" chk_q.stdout)"; return 1; }
    for r in chk_p chk_q; do
        n=$(grep -c "^AG stats" $r.stdout); g=$(grep -c "^GRADCHECK" $r.stdout)
        [ "$n" -ge 3 ] && [ "$g" -ge "$n" ] || { echo "  $r: $n analytic steps, $g gradient checks"; return 1; }
        ! grep "^GRADCHECK" $r.stdout | grep -q -v "n_fail=0 " || { echo "  $r: a gradient check failed"; return 1; }
        ! grep "^AG stats" $r.stdout | grep -q -v -E "em_steps\(W/R/F\)=[0-9]+/0/[0-9]+ .* fd_fallbacks=0 " || { echo "  $r: a rate step or a finite-difference fallback"; return 1; }
        echo "  $r: $n analytic steps, $g gradient checks, all clean"
    done
    # the rate parameters join the step: alpha and p-inv from round 1 (19 frequencies + 2) ...
    ! grep "^AG stats" chk_p.stdout | grep -q -v " parameters=21 " || { echo "  -p +I+G: a step without alpha and p-inv"; return 1; }
    # ... free rates from round 2 under -p (3 partitions: the first 3 steps hold the frequencies only)
    "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+FO+R3 -n 0 -nparam 4 -nt 1 -seed $SEED --prefix fr_p -redo \
        --analytical-gradients --ag-stats > fr_p.stdout 2>&1 || { echo "  -p +R run failed: $(grep -m1 -E "ERROR|Assertion" fr_p.stdout)"; return 1; }
    [ "$(grep "^AG stats" fr_p.stdout | head -3 | grep -c " parameters=19 ")" = "3" ] \
        && [ "$(grep "^AG stats" fr_p.stdout | tail -n +4 | grep -c " parameters=23 ")" -ge 3 ] \
        && ! grep "^AG stats" fr_p.stdout | tail -n +4 | grep -q -v " parameters=23 " \
        || { echo "  -p +R: expected 3 steps of 19 parameters, then steps of 23"; return 1; }
    echo "  rates in the step: alpha and p-inv from round 1, free rates from round 2"
    for a in off on; do
        f=""; [ "$a" = "on" ] && f="--analytical-gradients --ag-stats"
        # +I+G under -p: with the rates in the step the loop needs no more rounds and ends no lower
        # shellcheck disable=SC2086
        "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+FO+I+G4 -n 0 -nt 1 -seed $SEED --prefix ig_$a -redo $f > ig_$a.stdout 2>&1 || { echo "  +I+G run failed (flag $a)"; return 1; }
        # -q with a re-estimated +R: the standard optimizer's stop, with and without the flag
        # shellcheck disable=SC2086
        "$BIN" -s "$WD/turtle_aa.fasta" -q "$WD/turtle_aa.nex" -m LG+FO+R2 -n 0 -nparam 3 -nt 1 -seed $SEED --prefix stop_$a -redo $f > stop_$a.stdout 2>&1
        rc=$?
        [ "$rc" != "0" ] && grep -q "Unsupported -spj" stop_$a.stdout || { echo "  -q with +R, flag $a: expected the 'Unsupported -spj' stop (exit $rc)"; return 1; }
        # small models take the step too (HKY, GTR+G per partition), and a fixed matrix steps on its rates alone
        # shellcheck disable=SC2086
        "$BIN" -s "$EX/example.phy" -p "$EX/example.nex" -te "$HERE/data/example_gtr_g.nwk" -nt 1 -seed $SEED --prefix small_$a -redo $f > small_$a.stdout 2>&1 || { echo "  small-model run failed (flag $a)"; return 1; }
        # shellcheck disable=SC2086
        "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+I+G4 -n 0 -nt 1 -seed $SEED --prefix ro_$a -redo $f > ro_$a.stdout 2>&1 || { echo "  rate-only run failed (flag $a)"; return 1; }
    done
    [ "$(grep -c "^AG stats" small_on.stdout)" -ge 3 ] && ! grep -q "not applicable" small_on.stdout || { echo "  small models: no analytic step, or a warning"; return 1; }
    awk -v a="$(logl_of small_off.iqtree)" -v b="$(logl_of small_on.iqtree)" 'BEGIN { exit (b >= a - 0.1) ? 0 : 1 }' \
        || { echo "  small models: flag on $(logl_of small_on.iqtree) below flag off $(logl_of small_off.iqtree)"; return 1; }
    echo "  -q stop with +R: same with and without the flag; small models: $(logl_of small_on.iqtree) against $(logl_of small_off.iqtree)"
    r=$(grep -m1 -o "took [0-9]* rounds" ro_off.stdout | grep -o "[0-9]*"); n=$(grep -m1 -o "took [0-9]* rounds" ro_on.stdout | grep -o "[0-9]*")
    [ "$(grep -c "^AG stats" ro_on.stdout)" -ge 3 ] && ! grep "^AG stats" ro_on.stdout | grep -q -v " parameters=2 " \
        && [ -n "$r" ] && [ -n "$n" ] && [ "$n" -le "$r" ] && awk -v a="$(logl_of ro_off.iqtree)" -v b="$(logl_of ro_on.iqtree)" 'BEGIN { exit (b >= a - 0.1) ? 0 : 1 }' \
        || { echo "  LG+I+G4: flag on $(logl_of ro_on.iqtree) in $n rounds, flag off $(logl_of ro_off.iqtree) in $r rounds"; return 1; }
    echo "  LG+I+G4 (rates alone): $n rounds with the flag, $r without; $(logl_of ro_on.iqtree) against $(logl_of ro_off.iqtree)"
    # a fixed matrix with free rates: no step in round 1, then the 4 rate parameters; nothing to estimate: silent
    "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+R3 -n 0 -nparam 4 -nt 1 -seed $SEED --prefix ror -redo \
        --analytical-gradients --ag-stats > ror.stdout 2>&1 || { echo "  LG+R3 run failed"; return 1; }
    n=$(grep -c "^AG stats" ror.stdout)
    [ "$n" -ge 3 ] && [ "$n" -le 6 ] && ! grep "^AG stats" ror.stdout | grep -q -v " parameters=4 " || { echo "  LG+R3: $n steps, expected rounds 2 and 3 with 4 parameters"; return 1; }
    "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG -n 0 -nt 1 -seed $SEED --prefix none -redo \
        --analytical-gradients --ag-stats > none.stdout 2>&1 || { echo "  LG run failed"; return 1; }
    [ "$(grep -c "^AG stats" none.stdout)" = "0" ] && ! grep -q "not applicable" none.stdout || { echo "  LG without free parameters: a step or a warning"; return 1; }
    echo "  LG+R3: $n steps from round 2; LG alone: no step, no warning"
    r=$(grep -m1 -o "took [0-9]* rounds" ig_off.stdout | grep -o "[0-9]*"); n=$(grep -m1 -o "took [0-9]* rounds" ig_on.stdout | grep -o "[0-9]*")
    [ -n "$r" ] && [ -n "$n" ] && [ "$n" -le "$r" ] && awk -v a="$(logl_of ig_off.iqtree)" -v b="$(logl_of ig_on.iqtree)" 'BEGIN { exit (b >= a - 0.1) ? 0 : 1 }' \
        || { echo "  -p +I+G: flag on $(logl_of ig_on.iqtree) in $n rounds, flag off $(logl_of ig_off.iqtree) in $r rounds"; return 1; }
    echo "  -p +I+G: $n rounds with the flag, $r without; $(logl_of ig_on.iqtree) against $(logl_of ig_off.iqtree)"
    # +F2 per partition: with 8 partitions and 4 threads the partitions break symmetry concurrently
    for t in 1 4; do
        "$BIN" -s "$WD/turtle_aa.fasta" -p "$HERE/data/turtle_aa_8.nex" -m LG+F2+G4 -n 0 -nparam 4 -nt $t -seed $SEED --prefix mix$t -redo \
            --analytical-gradients > mix$t.stdout 2>&1 || { echo "  +F2 run at $t threads failed"; return 1; }
    done
    within "$(logl_of mix1.iqtree)" "$(logl_of mix4.iqtree)" 0.01 || { echo "  +F2: -nt 1 $(logl_of mix1.iqtree), -nt 4 $(logl_of mix4.iqtree)"; return 1; }
    echo "  +F2 per partition: -nt 1 and -nt 4 agree ($(logl_of mix1.iqtree))"
    # a tree search under -q with the root taxon missing from a partition: the step runs after NNI
    "$BIN" -s miss.fasta -q "$WD/turtle_aa.nex" -m LG+FO+G4 -n 5 -nparam 3 -nt 1 -seed $SEED --prefix srch -redo \
        --analytical-gradients --ag-stats > srch.stdout 2>&1 || { echo "  -q search failed: $(grep -m1 -E "ERROR|Assertion" srch.stdout)"; return 1; }
    n=$(sed -n '/INITIALIZING CANDIDATE TREE SET/,/FINALIZING TREE SEARCH/p' srch.stdout | grep -c "^AG stats")
    [ "$n" -ge 1 ] || { echo "  -q search: no analytic step inside the search"; return 1; }
    ! grep "^AG stats" srch.stdout | grep -q -v " fd_fallbacks=0 " || { echo "  -q search: a finite-difference fallback"; return 1; }
    echo "  -q search with a missing root taxon: $(grep -c "^AG stats" srch.stdout) analytic steps, $n inside the search: PASS"
}

robust_x_weights_only() {   # a mixture with only its weights free: the standard optimizer with a warning, except beside free rates
    local a f m WHY="not applicable (mixture with only its weights free)"
    for a in off on; do
        f=""; [ "$a" = "on" ] && f="--analytical-gradients --ag-stats"
        # shellcheck disable=SC2086
        "$BIN" -s "$EX/aa_example.phy" -m LG+C10+G4 -mwopt -te "$HERE/data/aa_example_lg.nwk" -nt 1 -seed $SEED --prefix g_$a -redo $f > g_$a.stdout 2>&1 || { echo "  +G run failed (flag $a)"; return 1; }
        # shellcheck disable=SC2086
        "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+C10+G4 -mwopt -n 0 -nparam 3 -nt 1 -seed $SEED --prefix p_$a -redo $f > p_$a.stdout 2>&1 || { echo "  -p run failed (flag $a)"; return 1; }
    done
    grep -q "$WHY" g_on.stdout && [ "$(grep -c "^AG stats" g_on.stdout)" = "0" ] || { echo "  +G: no warning, or an analytic step"; return 1; }
    within "$(logl_of g_off.iqtree)" "$(logl_of g_on.iqtree)" 1e-4 || { echo "  +G: flag on $(logl_of g_on.iqtree), flag off $(logl_of g_off.iqtree)"; return 1; }
    # under -p the reason is printed once for all partitions
    [ "$(grep -c "$WHY" p_on.stdout)" = "1" ] && [ "$(grep -c "^AG stats" p_on.stdout)" = "0" ] || { echo "  -p: the warning not exactly once, or an analytic step"; return 1; }
    within "$(logl_of p_off.iqtree)" "$(logl_of p_on.iqtree)" 1e-4 || { echo "  -p: flag on $(logl_of p_on.iqtree), flag off $(logl_of p_off.iqtree)"; return 1; }
    echo "  +G: standard optimizer with the warning, same lnL ($(logl_of g_on.iqtree)); -p: warned once, same lnL ($(logl_of p_on.iqtree))"
    # beside free rates the analytic path stays on one alignment; under -p the standard step, warned
    "$BIN" -s "$EX/aa_example.phy" -m LG+C10+R3 -mwopt -te "$HERE/data/aa_example_lg.nwk" -nt 1 -seed $SEED --prefix r_on -redo \
        --analytical-gradients --ag-stats > r_on.stdout 2>&1 || { echo "  +R run failed"; return 1; }
    [ "$(grep -c "^AG stats" r_on.stdout)" -ge 1 ] && ! grep -q "not applicable" r_on.stdout || { echo "  +R: no analytic step, or a warning"; return 1; }
    "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+C10+R3 -mwopt -n 0 -nparam 3 -nt 1 -seed $SEED --prefix pr_on -redo \
        --analytical-gradients --ag-stats > pr_on.stdout 2>&1 || { echo "  -p +R run failed"; return 1; }
    [ "$(grep -c "$WHY" pr_on.stdout)" = "1" ] && [ "$(grep -c "^AG stats" pr_on.stdout)" = "0" ] || { echo "  -p +R: the warning not exactly once, or an analytic step"; return 1; }
    echo "  +R: analytic on one alignment, standard step under -p: PASS"
}

ROBUST=(x_abort_resume x_ckp_crosscompat x_modelfinder x_pmsf x_gammai_restart x_fault x_threads_partitions x_em_repeat x_edge_linked x_weights_only)

# ---- joint suite: -S --model-joint with a linked profile mixture ----
JOINT_ARGS="-s $WD/turtle_aa.fasta -S $WD/turtle_aa.nex -m LG+G4 --model-joint GTR20+FMIX{C10pi1,C10pi2} --link-exchange-rates -mfopt --gtr20-model LG -n 0 -nt 1 -seed $SEED"

# linked model of each partition in PREFIX.best_model.nex (the MIX{...} part, without its own +G4{alpha})
linked_strings() { grep -E "^ *MIX\{" "$1" | sed -E 's/\}\+G4\{.*/}/' | sort -u; }

robust_j_linked() {   # the run completes, no per-partition AG step, one linked model across partitions
    # shellcheck disable=SC2086
    "$BIN" $JOINT_ARGS --loop-model 1 -me 1 --prefix j -redo --analytical-gradients --ag-stats > j.stdout 2>&1 || { echo "  joint run failed: $(grep -m1 -E "ERROR|Assertion" j.stdout)"; return 1; }
    [ "$(grep -c "AG stats" j.stdout)" = "0" ] || { echo "  a partition ran its own AG step on the linked model"; return 1; }
    grep -q "not applicable (model linked" j.stdout && { echo "  per-partition warning not silenced"; return 1; }
    [ "$(linked_strings j.best_model.nex | wc -l | tr -d ' ')" = "1" ] || { echo "  partitions ended with different linked models"; return 1; }
    echo "  linked model shared and intact: PASS"
}

# --start-points on the +Fk shorthand: one start, distinct profiles, the same in every partition
JOINT_FK_ARGS="-s $WD/turtle_aa.fasta -S $WD/turtle_aa.nex -m LG+G4 --model-joint GTR20+F2 -n 0 -nt 1 -seed $SEED --loop-model 1 -me 1 --analytical-gradients"
# per partition, the profiles of the linked model (one "FO{...}" per class) at the start of the joint step
robust_j_start_points() {
    local mode n
    for mode in warm cold; do
        # shellcheck disable=SC2086
        "$BIN" $JOINT_FK_ARGS --start-points $mode --prefix $mode -redo > $mode.stdout 2>&1 || { echo "  $mode run failed: $(grep -m1 -E "ERROR|Assertion" $mode.stdout)"; return 1; }
        grep -q "Start points ($mode, --start-points): 2 profiles of .* set in all 3 partitions" $mode.stdout || { echo "  $mode start not applied"; return 1; }
        grep -q "stopped at the round limit (1 round)" $mode.stdout || { echo "  $mode: no warning at the round limit"; return 1; }
        [ "$(linked_strings $mode.best_model.nex | wc -l | tr -d ' ')" = "1" ] || { echo "  $mode: partitions ended with different linked models"; return 1; }
        n=$(linked_strings $mode.best_model.nex | grep -o "FO{[^}]*}" | sort -u | wc -l | tr -d ' ')
        [ "$n" = "2" ] || { echo "  $mode: the two profiles are not distinct"; return 1; }
        echo "  $mode: applied, $(grep -m1 -E "^Optimal log-likelihood" $mode.stdout)"
    done
    grep -q "symmetry broken with C10 profiles" warm.stdout || { echo "  warm did not use C10 profiles"; return 1; }
    echo "  start points: PASS"
}

robust_j_gradcheck() {   # summed analytic gradient vs central differences of the summed lnL
    local spec id args
    for spec in "fmix2_g4|$JOINT_ARGS" \
                "fo_r2|-s $WD/turtle_aa.fasta -S $WD/turtle_aa.nex -m LG+R2 --model-joint GTR20+FO -n 0 -nt 1 -seed $SEED"; do
        id="${spec%%|*}"; args="${spec#*|}"
        # shellcheck disable=SC2086
        "$BIN" $args --prefix $id -redo --ag-gradient-check-only > $id.stdout 2>&1
        local rc=$?
        echo "  $id: exit $rc, $(grep -m1 "GRADCHECK joint" $id.stdout | cut -c1-150)"
        [ "$rc" = "0" ] && grep -q "GRADCHECK joint .* n_fail=0" $id.stdout || return 1
    done
    echo "  joint gradient check: PASS"
}

# the linked model of PREFIX.mm.nex without its header comment
mm_models() { sed -n '/^begin models;/,$p' "$1"; }

robust_j_determinism() {   # 8 partitions: -T 1/4/8 give the same model (each partition tree single-threaded)
    local t ts="1 4 8" out="  logl"
    [ "$NCPU" -lt 8 ] && ts="1 4"   # IQ-TREE refuses -T above the core count (CI runners have 4 cores)
    for t in $ts; do
        "$BIN" -s "$WD/turtle_aa.fasta" -S "$HERE/data/turtle_aa_8.nex" -m LG+G4 --model-joint GTR20+F2 --start-points warm \
            --loop-model 2 -n 0 -T $t -seed $SEED --prefix t$t -redo --analytical-gradients > t$t.stdout 2>&1 || { echo "  -T $t failed"; return 1; }
        cmp -s <(mm_models t1.mm.nex) <(mm_models t$t.mm.nex) || { echo "  the model differs across thread counts"; return 1; }
        out="$out -T$t=$(logl_of t$t.iqtree)"
    done
    echo "$out; same model: PASS"
}

robust_j_quality() {   # same FMIX start: the analytic linked step ends no worse than finite differences
    local spec id args off on
    for spec in "fmix2|$JOINT_ARGS" "fo|-s $WD/turtle_aa.fasta -S $WD/turtle_aa.nex -m LG+G4 --model-joint GTR20+FO --gtr20-model LG -n 0 -nt 1 -seed $SEED"; do
        id="${spec%%|*}"; args="${spec#*|}"
        # shellcheck disable=SC2086
        "$BIN" $args --prefix ${id}_off -redo > ${id}_off.stdout 2>&1 || { echo "  $id flag-off run failed"; return 1; }
        # shellcheck disable=SC2086
        "$BIN" $args --prefix ${id}_on -redo --analytical-gradients > ${id}_on.stdout 2>&1 || { echo "  $id flag-on run failed"; return 1; }
        ! grep -q "round limit" ${id}_on.stdout || { echo "  $id: round-limit warning on a converged run"; return 1; }
        # the upper-bound warning names exactly the entries of the written matrix at 1e4 (fmix2: one, fo: none)
        local capped; capped=$(awk '/^model MM[0-9]*Q* =/ { f = 1; next } f && /;/ { exit } f' ${id}_on.mm.nex | tr ' ' '\n' | awk '$1 >= 9999.99' | wc -l | tr -d ' ')
        if [ "$capped" = "0" ]; then ! grep -q "reached the upper bound" ${id}_on.stdout
        else grep -q "WARNING: $capped exchangeabilit.* reached the upper bound" ${id}_on.stdout; fi \
            || { echo "  $id: upper-bound warning does not match the $capped capped entries"; return 1; }
        off=$(logl_of ${id}_off.iqtree); on=$(logl_of ${id}_on.iqtree)
        echo "  $id: flag-off $off, flag-on $on"
        awk -v a="$off" -v b="$on" 'BEGIN { exit (b >= a - 0.1) ? 0 : 1 }' || { echo "  $id: analytic run worse than finite differences"; return 1; }
    done
    # round trip: the written model reproduces the training likelihood on the training trees
    "$BIN" -s "$WD/turtle_aa.fasta" -S "$WD/turtle_aa.nex" -te fmix2_on.treefile -blfix -mdef fmix2_on.mm.nex -m MM2+G4 \
        -keep-ident -nt 1 -seed $SEED --prefix rt -redo > rt.stdout 2>&1 || { echo "  round-trip run failed: $(grep -m1 ERROR rt.stdout)"; return 1; }
    local a b; a=$(logl_of fmix2_on.iqtree); b=$(logl_of rt.iqtree)
    echo "  round trip: training $a, reloaded $b"
    awk -v a="$a" -v b="$b" 'BEGIN { d = a - b; if (d < 0) d = -d; t = 1e-6 * (a < 0 ? -a : a); if (t < 0.05) t = 0.05; exit (d <= t) ? 0 : 1 }' \
        || { echo "  the model file does not reproduce the training likelihood"; return 1; }
    echo "  quality and round trip: PASS"
}

robust_j_continue() {   # the round-limit warning's command continues from the trained model
    # shellcheck disable=SC2086
    "$BIN" $JOINT_FK_ARGS --start-points warm --prefix a -redo > a.stdout 2>&1 || { echo "  first run failed"; return 1; }
    grep -q "^model MM2GTR20 = GTR20+FMIX{" a.mm.nex || { echo "  a.mm.nex has no MM2GTR20"; return 1; }
    local cmd; cmd=$(grep -A1 "stopped at the round limit" a.stdout | tail -1 | sed -E "s#^ *iqtree3 #$BIN #")
    case "$cmd" in "$BIN "*"--model-joint MM2GTR20"*"--loop-model 1 -pre a.cont") ;; *) echo "  no continuation command: $cmd"; return 1 ;; esac
    eval "$cmd" > a.cont.stdout 2>&1 || { echo "  continuation failed: $(grep -m1 -E "ERROR|Assertion" a.cont.stdout)"; return 1; }
    ! grep -q "Start points" a.cont.stdout || { echo "  the continuation reset the start"; return 1; }
    local end start fin
    end=$(grep -m1 "^Optimal log-likelihood" a.stdout | awk '{print $NF}')
    start=$(grep -m1 -E "^1\. Log-likelihood" a.cont.stdout | awk '{print $NF}')
    fin=$(grep -m1 "^Optimal log-likelihood" a.cont.stdout | awk '{print $NF}')
    echo "  first run $end; continuation starts at $start, ends at $fin"
    awk -v e="$end" -v s="$start" -v f="$fin" 'BEGIN { exit (s >= e - 0.1 && f >= s - 0.1) ? 0 : 1 }' \
        || { echo "  the continuation did not start from the trained model"; return 1; }
    echo "  continuation: PASS"
}

# edge-linked partitions: the analytic linked step runs under -p and -q on a fixed tree
EDGE_ARGS="-s $WD/turtle_aa.fasta -m LG+G4 -n 0 -nt 1 -seed $SEED"
edge_gradcheck() {   # prefix: exit 0 and no failed component
    local rc=$?
    echo "  $1: exit $rc, $(grep -m1 -E "GRADCHECK joint|ERROR|Assertion" $1.stdout | cut -c1-150)"
    [ "$rc" = "0" ] && grep -q "GRADCHECK joint .* n_fail=0" $1.stdout
}
robust_j_edge_linked() {
    local pt p rc
    # shellcheck disable=SC2086
    "$BIN" $EDGE_ARGS -p "$WD/turtle_aa.nex" --model-joint GTR20+FO --gtr20-model LG --prefix a -redo --ag-gradient-check-only > a.stdout 2>&1
    edge_gradcheck a || return 1
    for pt in -p -q; do
        p=${pt#-}
        # shellcheck disable=SC2086
        "$BIN" $EDGE_ARGS $pt "$WD/turtle_aa.nex" --model-joint GTR20+F2 --start-points cold --prefix b_$p -redo \
            --analytical-gradients --ag-gradient-check-only > b_$p.stdout 2>&1
        edge_gradcheck b_$p || return 1
        # two rounds (-nparam 3; -nparam 1 would give none)
        # shellcheck disable=SC2086
        "$BIN" $EDGE_ARGS $pt "$WD/turtle_aa.nex" --model-joint GTR20+F2 --start-points cold -nparam 3 --prefix c_$p -redo \
            --analytical-gradients --ag-stats > c_$p.stdout 2>&1 || { echo "  $pt training failed: $(grep -m1 -E "ERROR|Assertion" c_$p.stdout)"; return 1; }
        [ "$(grep -c "^AG stats" c_$p.stdout)" = "0" ] || { echo "  $pt: a partition of the linked model took the per-partition step"; return 1; }
        [ "$(grep -c "^Start points (cold" c_$p.stdout)" = "1" ] || { echo "  $pt: start points not applied once"; return 1; }
        [ "$(grep "AG joint: step" c_$p.stdout | grep -c "fd fallbacks 0")" = "2" ] || { echo "  $pt: not two clean analytic joint steps"; return 1; }
        ! grep -q "(entry restored)" c_$p.stdout || { echo "  $pt: a joint step was restored"; return 1; }
        [ -s c_$p.mm.nex ] || { echo "  $pt: no .mm.nex"; return 1; }
        echo "  $pt training: 2 analytic joint steps, $(grep "Current log-likelihood at step" c_$p.stdout | tail -1)"
    done
    # -q with a re-estimated +R: the standard optimizer's stop, before any joint step
    "$BIN" -s "$WD/turtle_aa.fasta" -q "$WD/turtle_aa.nex" -m LG+R2 --model-joint GTR20+FO --gtr20-model LG -n 0 -nparam 2 -nt 1 -seed $SEED \
        --prefix e -redo --analytical-gradients > e.stdout 2>&1
    rc=$?
    [ "$rc" != "0" ] && grep -q "Unsupported -spj" e.stdout || { echo "  -q with +R: expected the 'Unsupported -spj' stop (exit $rc)"; return 1; }
    ! grep -q "AG joint" e.stdout || { echo "  -q with +R ran a joint step before the stop"; return 1; }
    # a tree search: the flag falls back with the warning
    "$BIN" -s "$WD/turtle_aa.fasta" -p "$WD/turtle_aa.nex" -m LG+G4 --model-joint LG+FO -n 1 -nparam 2 -nt 1 -seed $SEED --prefix d -redo \
        --analytical-gradients > d.stdout 2>&1 || { echo "  -p tree-search run failed"; return 1; }
    grep -q "not applicable to edge-linked partition models" d.stdout || { echo "  -p tree search: no fallback warning"; return 1; }
    ! grep -q "AG joint" d.stdout || { echo "  -p tree search used the analytic step"; return 1; }
    echo "  edge-linked partitions: PASS"
}

JOINT=(j_linked j_start_points j_gradcheck j_determinism j_quality j_continue j_edge_linked)

throttle() { while [ "$(jobs -rp | wc -l | tr -d ' ')" -ge "$MAXJOBS" ]; do sleep 1; done; }

ORDER=()
if [ "$SUITE" = "gradcheck" ] || [ "$SUITE" = "all" ]; then
    for e in "${GRAD[@]}"; do id="${e%%|*}"; ORDER+=("$id"); throttle; run_grad "$id" "${e#*|}" & done
fi
if [ "$SUITE" = "oracle" ] || [ "$SUITE" = "all" ]; then
    for e in "${ORACLE[@]}"; do
        IFS='|' read -r id amodel nwk imodel <<< "$e"
        ORDER+=("$id"); throttle; run_oracle "$id" "$amodel" "$nwk" "$imodel" &
    done
fi
if [ "$SUITE" = "threads" ] || [ "$SUITE" = "all" ]; then
    ORDER+=("t_threads"); throttle; run_threads &
fi
if [ "$SUITE" = "quality" ] || [ "$SUITE" = "all" ]; then
    for e in "${QUALITY[@]}"; do
        IFS='|' read -r id tol args <<< "$e"
        ORDER+=("$id"); throttle; run_quality "$id" "$tol" "$args" &
    done
    ORDER+=("q_partitions"); throttle; run_partitions &
    ORDER+=("q_recovery"); throttle; run_recovery &
    ORDER+=("q_starts"); throttle; run_starts &
    ORDER+=("q_udm_start"); throttle; run_udm_start &
    ORDER+=("q_warm_select"); throttle; run_warm_select &
fi
if [ "$SUITE" = "robust" ] || [ "$SUITE" = "all" ]; then
    for id in "${ROBUST[@]}"; do ORDER+=("$id"); throttle; robust_case "$id" & done
fi
if [ "$SUITE" = "joint" ] || [ "$SUITE" = "all" ]; then
    for id in "${JOINT[@]}"; do ORDER+=("$id"); throttle; robust_case "$id" & done
fi
wait

fail=0
for id in "${ORDER[@]}"; do
    cat "$REP/$id.txt"
    [ -f "$REP/$id.FAIL" ] && fail=1
done
echo "cases: ${#ORDER[@]}, failures: $(ls "$REP"/*.FAIL 2>/dev/null | wc -l | tr -d ' ')"
if [ "$fail" = "0" ]; then echo "AG TESTS PASSED"; else echo "AG TESTS FAILED"; fi
exit $fail
