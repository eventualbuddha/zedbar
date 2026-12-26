#!/usr/bin/env bash
# Summarize the output of scripts/bench-compare.sh, read from stdin, as Markdown.
#
# Usage: scripts/bench-compare.sh | scripts/bench-summary.sh
set -euo pipefail

# Percent change in a scan's instruction count worth pointing out. In CI,
# counts for the same code differ by up to about 0.015%.
threshold=0.1

LC_ALL=C awk -v threshold="$threshold" '
  # The benchmarks color their output in CI.
  { gsub(/\033\[[0-9;]*m/, "") }
  /^scan::/ {
    scans++
    name = $2
    sub(/:.*/, "", name)
  }
  $1 == "Instructions:" {
    split($2, counts, "|")
    if (counts[1] !~ /^[0-9]+$/ || counts[2] !~ /^[0-9]+$/ || counts[2] == 0) {
      print "no base count for " name > "/dev/stderr"
      failed = 1
      exit 1
    }
    change = (counts[1] - counts[2]) * 100 / counts[2]
    row = sprintf("| `%s` | %.2fM | %.2fM | %+.2f%% |\n", name, counts[2] / 1e6, counts[1] / 1e6, change)
    rows = rows row
    total++
    if (change >= threshold || change <= -threshold) {
      moved = moved row
      moves++
    }
  }
  END {
    if (failed) exit 1
    if (!total) {
      print "no scans in the input" > "/dev/stderr"
      exit 1
    }
    if (total != scans) {
      print "found counts for only " total " of " scans " scans" > "/dev/stderr"
      exit 1
    }
    header = "| Scan | Base | This PR | Change |\n| --- | ---: | ---: | ---: |\n"
    if (moves)
      printf "**Scan work:** %d of %d scans changed by %s%% or more.\n\n%s%s", moves, total, threshold, header, moved
    else
      printf "**Scan work:** none of the %d scans changed by %s%% or more.\n", total, threshold
    printf "\n<details><summary>Instruction counts for all %d scans</summary>\n\n%s%s\n</details>\n", total, header, rows
  }
'
