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
