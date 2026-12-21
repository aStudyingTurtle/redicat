#!/bin/sh
# Run from a REDiCAT source checkout. All destinations are user-writable.
set -eu
root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
fail() { echo "$*" >&2; exit 1; }

install_skill() {
    case "$1" in
      codex) parent=$HOME/.agents/skills ;;
      claude) parent=${CLAUDE_CONFIG_DIR:-$HOME/.claude}/skills ;;
    esac
    src=$root/skills/redicat
    dest=$parent/redicat
    if [ -e "$dest" ] || [ -L "$dest" ]; then
        diff -qr "$src" "$dest" >/dev/null ||
            fail "Existing skill differs at $dest. Review it before updating."
    else
        mkdir -p "$parent"
        cp -R "$src" "$dest"
    fi
    test -s "$dest/SKILL.md" && test -s "$dest/scripts/regions.sh" ||
        fail "Incomplete skill at $dest"
    echo "Skill: $dest"
}

install_cli() {
    version=$(awk -F '"' '/^version = / {print $2; exit}' "$root/Cargo.toml")
    prefix=${CARGO_INSTALL_ROOT:-${CARGO_HOME:-$HOME/.cargo}}
    bin=$prefix/bin/redicat
    if [ -z "${CARGO_INSTALL_ROOT:-}" ] && command -v redicat >/dev/null; then
        bin=$(command -v redicat)
    elif [ ! -x "$bin" ]; then
        PATH="${CARGO_HOME:-$HOME/.cargo}/bin:$PATH"
        export PATH
        command -v cargo >/dev/null && command -v rustc >/dev/null ||
            fail 'Install Rust and Cargo first. See docs/cli.md under Install.'
        cargo install --locked --path "$root" --root "$prefix"
    fi
    [ "$("$bin" --version)" = "redicat $version" ] ||
        fail "Expected redicat $version. Set CARGO_INSTALL_ROOT to a fresh directory to install separately."
    "$bin" bulk --help >/dev/null
    "$bin" bam2mtx --help >/dev/null
    help=$("$bin" call --help)
    for flag in --include-bed --exclude-bed --output-site-list; do
        echo "$help" | grep -q -- "$flag" || fail "This executable lacks $flag."
    done
    echo "REDiCAT $version: $bin"
    echo "For this shell: export PATH=\"${bin%/*}:\$PATH\""
}

install_bayes() {
    envdir=${REDICAT_VENV:-$root/.venv}
    if [ ! -e "$envdir" ]; then
        command -v "${PYTHON:-python3.12}" >/dev/null ||
            fail 'Install Python 3.12 or set PYTHON to its path. See docs/bayesian_model.md.'
        "${PYTHON:-python3.12}" -m venv "$envdir"
    fi
    py=$envdir/bin/python
    test -f "$envdir/pyvenv.cfg" && test -x "$py" ||
        fail "Expected a venv at $envdir. Set REDICAT_VENV to a fresh directory."
    "$py" -c 'import sys; sys.exit(sys.version_info[:2] != (3,12) or sys.prefix == sys.base_prefix)' ||
        fail 'Use a dedicated Python 3.12 venv.'
    "$py" -m pip install -r "$root/requirements-model-validation.txt"
    "$py" -m pip check
    "$py" "$root/redicat_bayes.py" --version
    JAX_PLATFORMS=cpu "$py" -c 'import jax, numpyro, pymc, arviz; print(jax.devices())'
    echo "Bayes: $py $root/redicat_bayes.py"
}

case ${1-} in
    codex|claude) install_cli; install_skill "$1" ;;
    cli) install_cli ;;
    skill-codex|skill-claude) install_skill "${1#skill-}" ;;
    bayes) install_bayes ;;
    *) echo 'Usage: sh scripts/install.sh codex|claude|cli|skill-codex|skill-claude|bayes' >&2; exit 2 ;;
esac
