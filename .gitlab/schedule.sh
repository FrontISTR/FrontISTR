#!/bin/sh
#
# Decide whether the daily or weekly jobs have to run and whether a pipeline may publish the
# development version, from the pipelines of the project
#
#   schedule.sh check           print the child pipeline to use: schedule-skip.yml if the last one that
#                               passed has the same commit, schedule-run.yml otherwise
#   schedule.sh newest          fail if the newest of the daily and manual pipelines has another commit
#   schedule.sh status N        print the result of the pipeline started in the last N hours
#                               (passed, skipped, failed, unfinished or missing; fail on the last three)
#
# check and status need SCHEDULE_TYPE, which is daily or weekly. status also works outside GitLab CI.
# Needs curl and jq.
# The pipelines are read without a token, as the project and its pipelines are public.
# The names of the pipelines are those of workflow:name in .gitlab-ci.yml.
#
set -eu

api=${CI_API_V4_URL:-https://gitlab.com/api/v4}/projects/${CI_PROJECT_ID:-8624151}
ref=${CI_COMMIT_BRANCH:-master}

names() {
    case "${SCHEDULE_TYPE:-}" in
        daily)  check_name="Daily check";  run_name="Daily build" ;;
        weekly) check_name="Weekly check"; run_name="Weekly test" ;;
        *) echo "SCHEDULE_TYPE must be daily or weekly: '${SCHEDULE_TYPE:-}'" >&2; exit 1 ;;
    esac
}

# pipelines SOURCE NAME [PARAMETER=VALUE...]: JSON array, newest first. An empty NAME stands for any name.
pipelines() {
    source=$1; name=$2; shift 2
    if [ -n "$name" ]; then set -- "name=$name" "$@"; fi
    for parameter in "$@"; do
        set -- "$@" --data-urlencode "$parameter"; shift
    done
    json=$(curl --fail --silent --show-error --retry 5 --max-time 60 --get "$api/pipelines" \
        --data-urlencode "ref=$ref" --data-urlencode "source=$source" \
        --data-urlencode "order_by=id" --data-urlencode "sort=desc" "$@")
    # A filter that the server ignores must not pass for the history of this type
    printf '%s' "$json" | jq --exit-status --arg source "$source" --arg name "$name" --arg ref "$ref" '
        if type == "array" and all(.[]; .source == $source and ($name == "" or .name == $name) and .ref == $ref)
        then . else error("unexpected answer of the pipelines API") end'
}

newest() {
    daily=$(pipelines schedule "Daily check" per_page=1)
    manual=$(pipelines web "" per_page=1)
    latest=$(printf '%s' "$daily$manual" | jq --raw-output --slurp 'add | max_by(.id) | "\(.sha) \(.web_url)"')
    if [ "${latest%% *}" != "$CI_COMMIT_SHA" ]; then
        echo "Superseded by a newer daily or manual pipeline: ${latest#* }" >&2
        return 1
    fi
}

check() {
    names
    last=$(pipelines parent_pipeline "$run_name" status=success per_page=1)
    last=$(printf '%s' "$last" | jq --raw-output '.[0].sha // empty')
    {
        echo "Type:        $SCHEDULE_TYPE"
        echo "Commit:      $CI_COMMIT_SHA"
        echo "Last passed: ${last:-none (no history)}"
        if [ -n "$last" ]; then echo "Changes:     $CI_PROJECT_URL/-/compare/$last...$CI_COMMIT_SHA"; fi
    } >&2
    if [ "$last" = "$CI_COMMIT_SHA" ]; then
        echo "Result:      skip, as this commit has already passed" >&2
        cat .gitlab/schedule-skip.yml
    else
        echo "Result:      run" >&2
        cat .gitlab/schedule-run.yml
    fi
}

status() {
    names
    found=$(pipelines schedule "$check_name" per_page=1)
    found=$(printf '%s' "$found" | jq --raw-output --argjson hours "$1" '
        .[] | select(now - (.created_at | sub("\\.[0-9]+"; "") | fromdate) < $hours * 3600)
        | "\(.id) \(.status) \(.sha) \(.web_url)"')
    if [ -z "$found" ]; then
        echo "$SCHEDULE_TYPE missing: no pipeline in the last $1 hours"
        return 1
    fi
    read -r id state sha url <<EOF
$found
EOF
    case $state in
        success)
            run=$(pipelines parent_pipeline "$run_name" "sha=$sha" status=success)
            run=$(printf '%s' "$run" | jq --argjson id "$id" 'any(.[]; .id > $id)')
            if [ "$run" = true ]; then result=passed; else result=skipped; fi ;;
        failed|canceled|canceling|skipped) result=failed ;;
        *) result=unfinished ;;
    esac
    echo "$SCHEDULE_TYPE $result: $sha $url"
    case $result in passed|skipped) ;; *) return 1 ;; esac
}

case "${1:-}" in
    check|newest) "$1" ;;
    status) status "${2:?hours}" ;;
    *) echo "usage: $0 check | newest | status HOURS" >&2; exit 1 ;;
esac
