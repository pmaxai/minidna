# Development

## Build and test

```
./build.sh                          # ./minidna, for this processor
./build.sh check                    # ./minidna-check, with address and undefined-behaviour sanitizers
./build.sh lib                      # ./libminidna.a, header src/minidna.h; link with -lpthread -lm
./build.sh unit                     # unittests/test_*.c, a test per core at a time; SEED=5 in front: other random cases in some
python3 tests/run.py                # all public tests (--quick, --check, --seed random, --stage N)
tools/fuzz.sh 600                   # random and damaged input against ./minidna-check, also comparing methods
tools/setup.sh                      # gets the rivals and the E. coli genome
python3 tests/bench.py              # benchmarks (--quick, --only NAME, --no-rivals)
```

- `unittests/test_search.c` compares all scan methods, processors, word shapes and thread counts on small pieces, so that every border between pieces gets tested. A new method goes into its list.
- `unittests/test_fasta.c` reads every possible byte at every place of a line with and without AVX2. `unittests/test_damage.c` damages the index and wants the same hits. `unittests/test_index.c` checks every position in it, and searches with words of every length, next to runs of N, too.
- `tools/fuzz.sh` also runs every search on an undamaged file a second time with other instructions and another method, and compares the answers.
- `tools/same.py ./minidna data/ecoli.fa 1 300` compares `auto`, `seeds` and `planes` for patterns of 25 to 2500 letters with up to 25% errors, which the fuzzer hardly has.
- `unittests/test_starts.c`, `test_costs.c` and `test_wave.c` compare `starts.c`, `costs.c` and `wave.c` with the slow way, one end, one window or one block at a time.
- `unittests/test_planes.c` compares `planes.c` with `query_costs`, lane by lane.
- `unittests/test_cells.c` compares `cells.c` with one end at a time, also with exact letters.
- `unittests/test_rows.c` and `test_sections.c` compare `rows.c` and `sections.c` at every level with one letter at a time.
- `unittests/test_seeds.c` compares lists of words made on one thread and on several, and the quick ways to list words with the usual one.
- `unittests/test_ranks.c` and `test_anchors.c` compare `ranks.c` and `anchors.c` with looking at every seed and every place.
- `unittests/test_bounds.c` compares `bounds.c` with the real costs: a place where a query fits must never be ruled out.
- `unittests/test_align.c` tests random alignments, also those that need the divide-and-conquer path.
- `unittests/test_library.c` stops searches with many hits anywhere, while other threads still work, and tests the rest of `minidna.h`, also with memory running out at every possible block (`limit_memory`, only in the checking build).
- gcc 13 aligns arrays wrongly for AVX-512 in the checking build (GCC bug 110027). Code with AVX-512 intrinsics therefore builds its constants without arrays on the stack.

## Measure

- `MINIDNA_TRACE=1 ./minidna search …` prints the time of every step and what the cost model expected.
- `tools/words.sh "-k 3 --forward-only -f p.fa" g.mdna 11,1 11,2 10,4` measures the seed scan for given word lengths and steps (with exact letters also `10,1,11`: 11 letters next to these; `0,1,11`: only those). The numbers at the top of `scan_seeds.c` come from it. Its numbers must not all be alike or near 0: then it reads the wrong line of the trace.
- `tools/sweep.py ./minidna g.mdna g.fa` times every scan method for 41 kinds of pattern, 20 batches and 10 sets of long reads and says where `auto` picked a slow one. Run it after changing a method or a number of the cost model.
- `python3 tools/compare.py` compares with Sassy, Edlib and Python, all with the genome in memory, for ten kinds of search from 10,000 to 100 million letters.
- `tools/repeats.c` writes a genome with repeats like those of a mammal (`gcc -O2 -o /tmp/repeats tools/repeats.c && /tmp/repeats 1 100000000 24 > g.fa`). In random genomes nearly nothing has to be verified; here it is up to half of the time.
- `perf` is missing on the usual machine, and valgrind does not know AVX-512. `gcc -pg` works: compile `src/*.c` with `-O2 -march=native -pg` and run `gprof`.
- In the native build even `MINIDNA_CPU=plain` contains AVX-512, because the compiler uses it everywhere. For honest numbers use `./build.sh portable`.
- The usual machines differ: some have AVX-512 VBMI (`triples`), some don't, and some have slow gathers although the system says "Not affected" (print `word_filter_delay`: 0.5 ns instead of 0). `MINIDNA_CPU=avx512` shows what the others would do. A machine with VBMI was the first to show that the processor stops fetching ahead at the end of each page; look at memory before counting instructions.
- Vector types of gcc and clang: use the processor's own size, and look at the assembly (`objdump -d build/fast/x.o`) for `vpinsrq` or loads and stores inside a loop. With AVX-512 only one shift can start per cycle, but two additions: `x + x` instead of `x << 1`.
- After a pause of 0.7 ms wide vectors run at a third of their speed for a while (EXPERIMENTS.md, "Wide vectors after a pause"). So measure searches of a few microseconds in a loop, and don't chase single slow ones.
- The machine is noisy: compare old and new alternately, several times, and take the best or middle values. Never run the fuzzer at the same time.

## Add a method

1. Write a `FindFn` (`search.h`): it gets queries and fills each one's windows. Every hit must lie in one window with its whole match, and windows are sorted and don't touch (`survivors_add` and `survivors_collect` in `check.h` take care of that).
2. Add it to the list in `search.c` and to `unittests/test_search.c`.
3. Measure it against the default and record it in `EXPERIMENTS.md`, also when it is dropped.
