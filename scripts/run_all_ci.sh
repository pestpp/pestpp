#!/bin/bash
# start every ci workflow by hand (workflow_dispatch) on a branch. a manual run of ci.yml is what
# turns on the jobs a push skips: the infrequent benchmarks (mf6_freyberg_tests.py,
# panther_stress_tests.py) and the full mac set. also starts the dev environment ci and the
# wheels build (publish=nowhere - it only builds and imports them, nothing is uploaded).
#
# usage: scripts/run_all_ci.sh [branch] [owner/repo]
#   branch      defaults to the current branch. it has to be pushed already - github runs the
#               commit on the remote branch, not your local one
#   owner/repo  the repo whose actions run it. defaults to gh's default for this checkout
#
# needs the gh cli, logged in (gh auth login).
#
# the free plan runs at most 5 mac jobs at once; a manual run of ci.yml alone starts 6, so some
# wait in the queue. mac-retry.yml re-runs any that get cancelled for that.

set -e

branch=${1:-$(git rev-parse --abbrev-ref HEAD)}
repo=$2
repo_arg=()
if [ -n "$repo" ]; then
    repo_arg=(-R "$repo")
fi

if ! command -v gh > /dev/null; then
    echo "gh cli not found - install it and run gh auth login"
    exit 1
fi

# github runs the remote branch, so say so if it isn't there or is behind the local one
remote_sha=$(gh api "repos/{owner}/{repo}/commits/$branch" --jq .sha "${repo_arg[@]}" 2> /dev/null || true)
if [ -z "$remote_sha" ]; then
    echo "branch '$branch' not found on the remote - push it first"
    exit 1
fi
local_sha=$(git rev-parse "$branch" 2> /dev/null || true)
if [ -n "$local_sha" ] && [ "$local_sha" != "$remote_sha" ]; then
    echo "note: the remote '$branch' is at ${remote_sha:0:8}, your local one is at ${local_sha:0:8}"
    echo "      ci runs the remote commit"
fi

echo "starting ci on '$branch' (${remote_sha:0:8})"
gh workflow run ci.yml --ref "$branch" "${repo_arg[@]}"
echo "  continuous integration (incl. infrequent benchmarks and the full mac set)"
gh workflow run ci-devenv.yml --ref "$branch" "${repo_arg[@]}"
echo "  development environment continuous integration"
gh workflow run wheels.yml --ref "$branch" -f publish=nowhere "${repo_arg[@]}"
echo "  wheels (publish=nowhere)"

# the runs take a moment to show up
sleep 5
echo
gh run list --branch "$branch" --event workflow_dispatch --limit 3 "${repo_arg[@]}"
