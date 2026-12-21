#!/usr/bin/env bash
# Exercise the real recipes without downloading the compiler for this fixture.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
checkout="$work/source checkout"
mkdir -p "$checkout/tools" "$work/bin"
cp "$root/Makefile" "$checkout/"
cp "$root/tools/"*.sh "$checkout/tools/"
cat > "$work/bin/dub" <<'DUB'
#!/usr/bin/env bash
for arg in "$@"; do
    case "$arg" in
        --compiler=ldc2) exit 0 ;;
    esac
done
printf '%s\n' "Dub was not given the detected compiler" >&2
exit 1
DUB
printf '#!/bin/sh\nexit 0\n' > "$work/bin/ldc2"
chmod +x "$work/bin/dub" "$work/bin/ldc2"
for target in all release test; do
    PATH="$work/bin:$PATH" make -C "$checkout" "$target"
done

# An explicitly selected Dub is one executable, including spaces in its path.
mkdir -p "$work/custom tools"
cat > "$work/custom tools/dub" <<'DUB'
#!/usr/bin/env bash
printf '%s\n' "$1" >> "$DUB_FIXTURE_LOG"
case "$1" in
    clean) exit 0 ;;
esac
for arg in "$@"; do
    [[ "$arg" == --compiler=ldc2 ]] && exit 0
done
exit 1
DUB
chmod +x "$work/custom tools/dub"
export DUB_FIXTURE_LOG="$work/custom.calls"
for target in all release test clean; do
    PATH="$work/bin:$PATH" make -C "$checkout" "$target" \
        DUB="$work/custom tools/dub" COMPILER=ldc2
done
printf 'build\nbuild\ntest\nclean\n' > "$work/expected.calls"
diff -u "$work/expected.calls" "$DUB_FIXTURE_LOG"

# The checked compiler and an explicit Dub suffice without fetching another one.
# Hide any ambient Dub; the stub installer records accidental invocation.
mkdir -p "$work/no-ambient-dub"
ln -s "$(command -v bash)" "$work/no-ambient-dub/bash"
ln -s "$work/bin/ldc2" "$work/no-ambient-dub/ldc2"
cat > "$checkout/tools/ensure_ldc.sh" <<'BOOTSTRAP'
#!/bin/sh
printf '%s\n' "Unnecessary compiler bootstrap" >&2
exit 99
BOOTSTRAP
make_path="$(command -v make)"
PATH="$work/no-ambient-dub" "$make_path" -C "$checkout" all DUB="$work/custom tools/dub"
