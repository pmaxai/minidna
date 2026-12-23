#!/bin/sh
# Build minidna.
#   ./build.sh         fast build    -> ./minidna
#   ./build.sh check   checking build (sanitizers) -> ./minidna-check
#   ./build.sh portable  runs on every processor of its architecture
#                      (x86-64-v2, ARMv8.0); AVX2/AVX-512 code is
#                      chosen at run time -> ./minidna
#   ./build.sh unit    build and run the unit tests in unittests/
#   ./build.sh threads  reports data races between threads -> ./minidna-threads
set -e
cd "$(dirname "$0")"

if [ -n "$CC" ]; then :; elif command -v gcc >/dev/null 2>&1; then CC=gcc; else CC=clang; fi

COMMON="-std=c17 -D_GNU_SOURCE -Wall -Wextra -Werror -Isrc"
LIBS="-lm -lpthread"
SANITIZE="-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer"
# A static program starts about 0.3 ms faster; not every system has the libraries for it.
STATIC=""
if echo 'int main(void){return 0;}' | $CC -static -x c -o /dev/null - $LIBS 2>/dev/null; then STATIC=-static; fi
JOBS=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)

# compile DIR FLAGS: every source file into DIR/<name>.o, on all cores
compile() {
    mkdir -p "$1"
    rm -f "$1"/*.o
    export CC FLAGS="$2" DIR="$1"
    ls src/*.c | xargs -P "$JOBS" -I{} sh -c '$CC $FLAGS -c -o "$DIR/$(basename "$1" .c).o" "$1"' _ {}
}

case "$1" in
check)
    compile build/check "$COMMON $SANITIZE"
    # shellcheck disable=SC2086
    $CC $SANITIZE -o minidna-check build/check/*.o $LIBS
    ;;
threads)
    # the server's concurrency: stops at data races
    compile build/threads "$COMMON -U_FORTIFY_SOURCE -O1 -g -fsanitize=thread"
    # shellcheck disable=SC2086
    $CC -fsanitize=thread -o minidna-threads build/threads/*.o $LIBS
    ;;
unit)
    compile build/check "$COMMON $SANITIZE"
    status=0
    LIB=$(ls build/check/*.o | grep -v '/main\.o$')
    for t in unittests/test_*.c; do
        [ -e "$t" ] || continue
        name=$(basename "$t" .c)
        # shellcheck disable=SC2086
        $CC $COMMON $SANITIZE -o "build/$name" "$t" $LIB $LIBS
        if "./build/$name"; then echo "ok   $name"; else echo "FAIL $name"; status=1; fi
    done
    exit $status
    ;;
"" | fast)
    # What this compiler takes without a complaint on this processor (clang
    # 18 warns about its own reading of newer ones, others have no native).
    ARCH=""
    for a in "-march=native" "-march=native -mno-avx10.1-256" "-march=x86-64-v2"; do
        # shellcheck disable=SC2086
        if echo 'int x;' | $CC $COMMON $a -x c -c -o /dev/null - 2>/dev/null; then ARCH=$a; break; fi
    done
    compile build/fast "$COMMON -O2 $ARCH"
    # shellcheck disable=SC2086
    $CC $STATIC -o minidna build/fast/*.o $LIBS
    ;;
portable)
    case "$(uname -m)" in
    x86_64 | amd64) ARCH="-march=x86-64-v2" ;;
    aarch64 | arm64) ARCH="-march=armv8-a" ;;
    *) ARCH="" ;;
    esac
    compile build/portable "$COMMON -O2 $ARCH"
    # shellcheck disable=SC2086
    $CC $STATIC -o minidna build/portable/*.o $LIBS
    ;;
*)
    echo "usage: ./build.sh [check|unit|portable|threads]" >&2
    exit 2
    ;;
esac
