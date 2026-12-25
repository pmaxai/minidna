# Architecture

A search has two steps:

1. **Find windows.** A method finds pieces of the genome that together contain every hit with its whole match. It may return too much (that costs time) but never too little (that would lose hits).
2. **Verify.** `verify.c` computes exact costs inside the windows, picks the hits, finds their starts and hands them on in order. Every answer comes from here, so all methods give identical output.

## Modules

| File | What |
|---|---|
| `main.c`, `shell.c`, `print.c` | command line, `minidna shell`, output |
| `genome.c`, `fasta.c`, `mdna.c` | a genome in memory (2 bits per letter); reading FASTA; reading and writing `.mdna` |
| `pattern.c`, `query.c` | patterns as sets of letters; a pattern on one strand with its bit masks, exact costs and starts (Myers' algorithm, one letter at a time) |
| `search.c` | picks the methods, runs both steps for batches of 1024 patterns |
| `cuts.c`, `seeds.c` | cuts patterns into parts, choosing by a cost model; lists the words that must stand near a hit |
| `scan_seeds.c`, `word_filter.c` | scan method `seeds`: looks up all words of all patterns in one pass |
| `scan_few.c`, `triple_filter.c`, `nibble_filter.c`, `word_groups.c` | scan methods `triples` and `nibbles`: seeds of few patterns, found up to 64 bytes at a time; sharing words out among groups |
| `scan_myers.c`, `lanes_layouts.h`, `lanes_template.h` | scan method `lanes`: Myers' algorithm on 4 to 64 parts of the genome at once |
| `scan_planes.c`, `planes.c`, `planes_template.h` | scan method `planes`: the distance table with one bit per lane, 128 to 512 parts of the genome at once |
| `scan_letters.c` | `lanes` or `planes` for each query that seeds don't help |
| `scan_bounds.c`, `bounds.c`, `bounds_template.h` | scan method `bounds`: tables that rule out up to 64 patterns at once, for exact letters or many patterns with many errors |
| `index.c`, `find_index.c` | building the index; finding windows with it |
| `buckets.c`, `ranks.c` | which seeds stand at a place: sorted by hash; or, for many short words, found by rank |
| `anchors.c` | where the exact letters stand (`--exact-end`), and which words are next to them |
| `check.c`, `sections.c`, `rows.c` | collects places where a word was found; compares a few letters next to it, 32 places at a time; then the query, 8 or 16 at a time |
| `verify.c`, `cells.c`, `wave.c`, `costs.c`, `starts.c`, `align.c` | step 2; costs and starts in 8-32 small windows at once; costs in one window, for long queries; in several at once, where `cells.c` would need too many diagonals; the starts of neighbouring hits; alignments |
| `minidna.c`, `minidna.h` | the library: open a file, memory or many short texts; search with a callback; close; prepared patterns |
| `text.c` | a prepared pattern in one short text, without allocating anything: a quick look for sections of the pattern, then exact costs only near what it found |
| `util.c` | errors, memory, threads (each begins on another processor than its caller), processor |
| `output.c` | buffered output of the command line |

## Areas and methods

`MINIDNA_<AREA>=<method>` picks one; the first is the default.

| Area | Methods |
|---|---|
| `SCAN` | `auto` (`triples`, `nibbles`, `seeds`, `bounds` or `planes`, whichever should be fastest), `seeds`, `triples` (fast with AVX-512 VBMI), `nibbles` (all three use `planes` or `lanes` for patterns that seeds don't help), `bounds` (up to 32 letters and 10 errors, else `seeds`), `lanes`, `planes` (up to 16384 letters, else `lanes`), `myers64` (everything is a window) |
| `INDEX` | `words`, `none` (always scan), `always` (never scan where the index can be used; for tests) |

For tests and measurements: `MINIDNA_CPU=plain`, `sse`, `avx2` or `avx512` (without VBMI) limits the instructions used, `MINIDNA_WORDS=LETTERS,STEP[,ANCHORED]` fixes the words of the seed scan (LETTERS 6 or 7 and STEP 1, 2 or 4 those of `bounds`; a third number 0 there: no second look), `MINIDNA_TRACE=1` prints the time of every step to stderr.

## Decisions

- **One form of the genome.** FASTA is packed while reading, so the search only knows packed letters. Letters other than ACGT are stored as A plus a list of runs. The fast steps ignore the list: an N taken for an A can only add windows, and `verify.c` looks at the list.
- **Seeds instead of comparing everything.** If k errors are shared out over parts, one part has few. For 23 letters and 3 errors, one half has at most 1 error; that leaves about 150 of the 4 million words of 11 letters, so nearly the whole genome is skipped after one table lookup. If the parts are longer than the words, only every 2nd to 64th position has to be read.
- **A cost model picks the word length, step and parts** (`choose_shape`, `cuts.c`), with nanoseconds measured by `tools/words.sh`. How fast the processor gathers differs too much for a fixed number, so that is measured in a microsecond. Mistakes there cost time, not hits.
- **Groups of parts have to fit, too.** The errors that a part may have leave a limit for every group of neighbouring parts as well, and in every hit one part and all groups around it stay below theirs. So a place where a word stands is only interesting if its pair of parts fits (`sections.c` looks at up to 16 letters of it) and then its block of up to 64 letters (`rows.c`). These limits are far lower than k: 4 parts with 11 errors have pairs with 5. That makes seeds the fastest way even for 1000 letters with 200 errors.
- **A word says how many errors it has.** Nearly all listed words use up the errors that their part may have, so the other letters of the pair may only have the rest: 3 instead of 5 for 100 letters with 25 errors, which 1 of 40 places passes instead of nearly all (`Seed.errors`).
- **A bit for every possible word.** For words of up to 12 letters that takes at most 2 MB, and counting the bits before one gives the number of its seed (`ranks.c`). So nothing has to be compared. Hundreds of thousands of seeds are first shared out into 64 groups by their words: then each group stays in the caches, and every thread makes some of them.
- **Few letters first.** Nearly every place where a word stands does so by chance, and 8 to 16 letters next to it show that. They fit into 16 bits, so 32 places are compared at once, and only 1 of 30 needs the whole query.
- **No branches where nothing can be guessed.** Whether a filter finds something, how many seeds a bucket holds, whether a position is divisible by 4: each wrong guess costs as much as 20-40 simple steps. So results are written down first and counted afterwards.
- **One load for two positions.** The words at two neighbouring positions share all but their outer letters, so an entry for the shared ones answers for both (`word_filter.h`). Memory is what the scan for many patterns waits for.
- **Long queries go along the vector.** The table of a query with more than 64 letters is computed in blocks of 64 rows, and each needs what the one above hands down at the same letter. If every block works one letter behind the one above, 4 or 8 of them fit into one vector (`wave.c`). So a short text is searched completely in the time that finding windows would take, and `lanes` does exactly that if it is faster.
- **Two vectors side by side, never longer than the processor's own.** In Myers' algorithm each step waits for the one before, so one vector leaves half of the processor idle (`lanes_template.h`). Vector types longer than the processor's vectors work, too, but gcc makes slow code for them.
- **One bit per lane where every letter has to be looked at.** Myers' algorithm needs an addition to go down a column, and a query of 23 letters leaves bits unused. `planes.c` holds one cell of 512 lanes in a vector instead, as two differences of one bit each: five steps per cell, no additions, nothing unused. The price is turning the text around, which all queries share. So its time depends on nothing but the letters of the query, and it is the way out for every other method.
- **All patterns in one pass.** The table holds the words of up to 1024 patterns, so many patterns cost little more than one.
- **Bad cases stay bounded.** When a pattern has so many candidates in a piece of the genome that comparing everything would be faster, the whole piece becomes a window.
- **The index is a sorted list of positions** (every 4th) with a table of the first letters. The bits that the position numbers don't need hold the next 1 to 5 letters, so longer words are found without looking at the genome. Words that begin alike lie together, so one index serves all shorter words. It knows how many places a pattern leads to, and the scan is used if that is faster. Because only every 4th position is there, words have to be listed for four offsets, and those that begin before their part, with any letters there, cost less than those that miss some of its letters.
- **Small windows side by side.** With many hits nearly every window holds one, and each needs costs and starts. `cells.c` computes the distance table for one window per 16-bit lane, cost and start in one number, but only a band of it: a hit with k errors cannot leave the diagonals -k to n - m + k. For the usual window of m + 2k letters these are 4k + 1. That leaves nothing to do afterwards. Exact letters are only other prices in their rows. A few windows alone still go one by one.
- **Exact letters are a rule for step 2.** With `--exact-start` or `--exact-end` no piece costs less than without, so every method for windows still finds all hits. `verify.c` computes the usual costs first, and only where these are low enough `starts_apply_exact` (`starts.c`) looks again: the same table with starts, for the letters between the exact ones, whose first row is 0 only behind the exact letters of the start.
- **Exact letters as anchors.** NGG stands at every 16th place only. So the part next to it may have more errors and far more words than others, because these are only looked up there, and the rest of the pattern needs fewer (`anchors.c`, `Shape.anchored`). The cost model decides; for up to 3 errors the usual way is as fast. Of 8 or more exact letters no other part is needed at all: they stand in every hit (`Cut.exact_only`).
- **Bounds where nearly every word is a seed.** With 5 errors next to an NGG the seeds have more words than there are different ones, so listing them says nothing. `bounds` asks the other way round: for each word of 6 or 7 letters a table holds a byte per pattern, the fewest errors this word costs it, and three entries added up at a place rule out nearly all of 64 patterns at once. Shifts between the words are priced like potentials: what one word gets back the next one pays, so the sum is right for every real alignment, but words that need different shifts become dear. That makes the bound 20 times as sharp (EXPERIMENTS.md, "How `bounds` prices shifts"). Where something passes, a second set of tables with other borders between its words asks again: it costs little more than comparing a single query and leaves a third, or with many errors half, of what would have to be compared.
- **Slices and rounds in `verify.c`** keep memory limited however many hits there are, and split a long window over several threads. The calling thread hands on one round and cuts the next while the others work on the one between; so the caller only ever sees its own thread.

- **Rounds instead of exact filters.** `nibbles` looks at two letters at a time, which every processor can do 16 to 64 times at once. That says little about many words, so they are shared out among 8 to 64 groups, looked at 8 per round, and the number of rounds is picked by calculating how many places would pass. `triples` does the same with three letters at a time.
- **Many short texts are one genome.** The library packs them one after another, a record for each, so that searching a column of a database runs at the speed of a genome.
- **The library does not look at the environment.** `setting` (`util.c`) returns nothing there: the switches are for tests, and `getenv` took a third of a search in a short text.
- **The library never ends the program.** `run_guarded` (`util.c`) keeps a list of all memory blocks of a call. When memory runs out, or the caller's callback wants to stop, it frees them and returns (`setjmp`/`longjmp`, one frame per thread). So the search code needs no error paths for memory. An open file is not in that list: if memory runs out in the moment of opening, its descriptor stays open. All names except those in `minidna.h` are hidden in `libminidna.a`.

## The `.mdna` file (version 1)

Little-endian: header with checksum (192 bytes), letters with 2 bits each, 128 zero bytes, list of records and runs of other letters (checksum in the header), then optionally the index: table and positions with 4 bytes per number, whose free bits hold the letters behind the word (`index_more` in the header; 0 in files written before that, which still work). `mdna.c` has the details.

Header and list are checked when the file is opened. Letters and index are not, because that would take as long as reading the whole file: damage in the letters can change answers but never leads to a crash. Every position from the index is compared with the genome when it is used, and its neighbours in the sorted list are looked at, too, so that a missing one is noticed; if a neighbour shares the word's letters in the table, the letters in its number have to be exactly right. If something is wrong, the index is ignored and the genome is scanned.
