#!/usr/bin/env bash
# Runs a user's script (a Hook, Custom Search or custom Gene Caller) the one way DRAM runs them:
# `script IN OUT [files...] [args]`, with OUT made empty first (docs/usage.md, Hooks).
#
#     run_user_script.sh WHAT SCRIPT IN OUT [files and args...]
#
# WHAT names the script in errors, e.g. "Hook amg_flags".
set -euo pipefail
what=$1
script=$2
shift 2
if [ "$(head -c 2 "$script")" != '#!' ]; then
    echo "$what: $(basename "$script") must start with a #! line (e.g. #!/usr/bin/env python3), so DRAM can run it." >&2
    exit 1
fi
cp "$script" run_script && chmod +x run_script
mkdir -p OUT
# So a script can import dram_rules, the same copy Refine runs
export PYTHONPATH="$(dirname "$(realpath "${BASH_SOURCE[0]}")")/rules/src${PYTHONPATH:+:$PYTHONPATH}"
exec ./run_script "$@"
