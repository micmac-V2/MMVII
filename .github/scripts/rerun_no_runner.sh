#!/bin/bash
# Runs again the failed jobs of a run while some of them got no runner, at most MAX_RERUNS times for each job.
# A job that ran and failed is a real failure: it is not a reason to run again.
# usage: rerun_no_runner.sh <run id>      (in GitHub Actions: needs GH_TOKEN and GITHUB_REPOSITORY)
set -euo pipefail
RUN=$1
MAX_RERUNS=3
WAIT=${WAIT:-60}   # seconds between two looks at the run
API=repos/$GITHUB_REPOSITORY/actions/runs/$RUN

while true; do
  until [ "$(gh api "$API" -q .status)" = completed ]; do sleep "$WAIT"; done
  if [ "$(gh api "$API" -q .conclusion)" != failure ]; then echo "run not failed: done"; exit 0; fi
  LAST=$(gh api "$API" -q .run_attempt)
  # one line "attempt <tab> name" for each job of each attempt that no runner took
  NO_RUNNER=$(gh api --paginate "$API/jobs?filter=all&per_page=100" -q '.jobs[]
      | select(.conclusion != "success" and .conclusion != "skipped" and (.runner_id // 0) == 0 and (.steps | length) == 0)
      | "\(.run_attempt)\t\(.name)"')
  NAMES=$(awk -F'\t' -v last="$LAST" '$1 == last {print $2}' <<< "$NO_RUNNER")
  if [ -z "$NAMES" ]; then echo "attempt $LAST: no job without runner, real failure: not run again"; exit 0; fi
  while read -r NAME; do
    N=$(awk -F'\t' -v name="$NAME" '$2 == name' <<< "$NO_RUNNER" | wc -l)
    echo "attempt $LAST: '$NAME' got no runner ($N times)"
    if [ "$N" -gt "$MAX_RERUNS" ]; then echo "already run again $MAX_RERUNS times: given up"; exit 0; fi
  done <<< "$NAMES"
  gh run rerun "$RUN" --failed
  # wait for the new attempt, else the old one is read again
  until [ "$(gh api "$API" -q .run_attempt)" -gt "$LAST" ]; do sleep "$WAIT"; done
done
