#!/usr/bin/env bash
set -euo pipefail

# Use the system Python 3 with the installed SeedSizer dependencies.
# The generic `python` command and the copied .venv are unsuitable here.
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
exec /usr/bin/python3 "$script_dir/SeedSizer.py" "$@"
