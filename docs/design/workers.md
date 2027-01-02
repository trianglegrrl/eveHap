# R3: `--workers`, samples classified in parallel in one run

Draft 2, 2026-12-29: draft 1 reviewed (adversarial-reviewer), the review challenged
(review-challenger: 2 findings hold, 4 corrected, 0 wrong, 1 not required). What changed is
under "Review outcome" at the end, and that section overrides the text above it where they
differ. Built as `evehap/workers.py`. R27, at the end, extends it to a FASTA and to
several files, and overrides what is above it where they differ.

## What it is for

`evehap classify` uses one core. R9 (`validation/results/benchmark/r9/`) measured the
2,534-sample 1000 Genomes VCF at 144 s on one core against Haplogrep 3's 30 s, and the same
file split by hand into 4 and 20 VCFs, a process on each, at 40 s and 10 s with 0 calls
differing. Splitting is something a user has to know to do (`bcftools view -s`), and each
piece pays start-up. `--workers N` does the split inside one run.

It closes the wall-clock gap on a machine with spare cores. It does not close the gap in CPU
seconds (about 5 times); that is for the scorer and the readers themselves.

## What is in scope

One option on `evehap classify`: `--workers N`, default 1. With 1 nothing changes: the code
path is today's, and no pool is made. With N above 1:

- **A multi-sample VCF** is read and classified in units of `SAMPLES_PER_PASS` (64; 512 since
  R17, which made a pass over the records cheap and a unit hold less a sample) samples,
  the batches `VCFAdapter.extract_profiles` already reads the records once for. A unit is
  "read this batch and classify its samples".
- **A FASTA** is done in units of 64 records.
- **Several input files** (the usual BAM case) are one unit each, for a file that is not
  split as above.

R3 as written names only the VCF. FASTA and several files are included because the unit and
the ordering machinery are the same, and R9 has the FASTA 6.9 times behind and a BAM batch
scaling linearly to 20 processes. The reviewer may say to ship the VCF alone first.

Out of scope: threads inside one sample (a single deep BAM stays one core), the Python API
(`evehap.classify` keeps one core), and the Nextflow and Snakemake pipelines, which already
run one process an input and should pass no `--workers`.

## Design

**Workers are processes** from `concurrent.futures.ProcessPoolExecutor` with the `spawn`
start method on every platform. Each worker builds its own classifier from the same options
when it starts (1.8 s on popmix-fast after R10). `fork` would share the parent's tables on
Linux, but it is not safe on macOS, it would make the two platforms run different code, and
htslib and the aligners hold state a forked child should not inherit. The price is 1.8 s of
CPU and about 125 to 190 MB a worker.

**Units, not samples, cross the process boundary.** The parent lists the units without
reading any genotype (the VCF header's sample names; the FASTA's record offsets; the file
list). A worker receives (file, format, adapter arguments, which samples) and returns, for
its unit, the result rows and every line it would have printed to stderr, in order.

**Output is the same as with one worker.** The parent takes the units' answers in input
order (not completion order) and, for each, prints its stderr lines and appends its rows. So
the rows, their order, and the order of the lines on stderr are those of a 1-worker run. A
note that is said once a file (`_warn_once`) is de-duplicated by the parent across a file's
units.

**Errors keep today's meaning.** A sample that cannot be read or classified fails that
sample only, inside the worker, as now. A file that cannot be read gives one failed row and
stops that file: when a unit reports a file-level failure the parent keeps that file's
earlier units, drops its later ones and goes on to the next file. A worker that dies (killed
for memory, a crash in a C library) fails the run with a message naming the unit; rows
already written by earlier units are kept, as Ctrl-C keeps them.

**Ctrl-C** stops the pool and keeps every row from the units finished before it, in order,
as the 1-worker run keeps every row finished.

**Memory** is bounded: at most 2 x N units are submitted ahead of the one being written, so
the parent never holds more than that many units' rows waiting.

**`--workers` above the number of units or of cores** is allowed and uses what there is. A
value below 1 is a usage error. The option is recorded nowhere in the output: it changes no
call, and a row must not differ between a 1-worker and an N-worker run.

**What a worker must not do:** print (it returns its lines), write output files, or read
state from the parent other than its arguments. `--debug` tracebacks are returned as lines
like any other.

## Proof

- **Same output, byte for byte:** for each input kind, the TSV and JSON written and the
  stderr text with `--workers 1`, 2 and 5 are equal. Tests on small files: a VCF of 150
  samples (three units), a FASTA of 150 records, five BAM fixtures, and a mix of files with
  a failing sample in the middle, an unreadable file in the middle, and a file that fails
  after its first unit.
- **A worker that dies** fails the run and keeps earlier rows: a test that kills one.
- **No pool with one worker:** a test that `--workers 1` never imports `concurrent.futures`.
- **The standing comparison** on popmix-fast, `--workers 1` against 4 and 20, every field
  from `sample_id` to `tied_nodes`: the 1000 Genomes VCF and FASTA on three trees and the
  AADR, HGDP and NYGC BAM sets; 0 differ, and stderr equal. The truth simulation runs its
  own pool of single-sample calls, so it does not exercise this and is not rerun for it.
- **Time and memory** with `scripts/benchmark.py`'s inputs at 1, 4 and 20 workers, beside
  R9's hand-split figures (40 s and 10 s for the VCF), with the peak memory of the whole
  process tree.

## Review outcome

1. **Scope is the multi-sample VCF alone.** A FASTA cannot be cut at record offsets (the
   golden file is gzip; an error's text carries the line number in the whole file), and 64
   records a unit caps a 129-record file at about twice as fast. Later, if wanted: the parent
   reads the records and sends small units. Several files a run come after the VCF. A VCF of
   one batch, any other format, and a run with the damage filter are read by one process.
2. **The proof compares commits, then worker counts, on every field.** `91cc5c5` against the
   branch at 1 worker, then 1 against 4 and 20, on whole TSV and JSON files (provenance
   excepted between commits), not on `sample_id` to `tied_nodes` only, which leaves out the
   five minor-allele fields.
3. **A worker does not read the tree.** The parent pickles its classifier before its first
   sample (1.4 MB, 0.013 s to load) and every worker starts from that, so no tree warning is
   printed again and every unit is scored on the tree the parent hashed. Each worker still
   builds its tables (1.3 s).
4. **A worker that stops cannot be named.** Every unfinished unit gets the same
   `BrokenProcessPool`. The file ends with a failed row saying how many samples were finished;
   the rows before it are kept and the exit code is that of a failed file. Workers ignore
   SIGINT (the terminal sends it to every process) and the parent terminates them on Ctrl-C,
   since a worker left to finish its unit holds the run for seconds.
5. **stderr is taken by redirecting the worker's `sys.stderr`** around each sample, not by
   collecting `say` lines: tracebacks use `click.echo` and one warning uses `warnings.warn`.
   The `--debug` flag is passed to the worker, which has no click context to read it from.
   A file's notes travel apart from a sample's lines so the parent says each once a file.
6. **"A file that fails after its first unit"** cannot happen to a VCF that does not change,
   since every batch reads every record; the test injects the fault.
7. The open questions: `spawn` everywhere; the VCF alone; stderr replayed in order; no
   `--workers` in the pipelines, which run one process an input.

Phrase corrected: 20 BAMs on 20 processes ran 13 times as fast as on one, not 20 times.

## R27: a FASTA and several files

Designed 2027-01-01, reviewed (adversarial-reviewer) and the review challenged
(review-challenger: 3 findings hold, 2 corrected, 0 wrong, 0 not required, 1 added); built
as `evehap/worker_run.py` (the parent's side) and `evehap/workers.py` (a worker's). Why:
Haplogrep 3 uses every core it is given, and R14 and R20, the remaining one-core FASTA work,
were stopped (owner, R-273).

**Units.** One pool serves the run, and each input file is split or whole:

- **A FASTA of two or more records to report** is read by the parent exactly as one process
  reads it (`FASTAAdapter.chosen_records`: gzip, line numbers in errors, duplicate ids,
  `--sample-id`), and the records go to workers as text: at most 32 a unit
  (`UNIT_RECORDS`), fewer where the file is small, so that it is cut into four units a
  worker or more (`unit_records`), and a unit is closed at about 1 MB of sequence
  (`UNIT_BASES`) whatever its records. A worker places, aligns and classifies. Reading is
  about 1% of a FASTA's time, so the parent is no bottleneck; the review's first draft of R3
  was right that a worker cannot seek into the file, and this does not.
  The cap is for a file of long records (padded, or not mtDNA): without it 32 such records
  a unit, two units ahead a worker, took 2,633 MB on 2 workers where the cap takes 1,122
  MB; on genomes it changes nothing (80 units of the 2,534 either way).
- **A VCF of more than one batch** goes a batch a unit, as in R3.
- **Any other file is one unit**: a BAM, a CRAM, an HSD, an array export, a FASTA of one
  record, a VCF of one batch, a file that cannot be read. The worker runs
  `inputs._file_rows`, the code of a one-worker run, with its stderr taken at the file
  descriptor, so that what htslib writes there itself comes back in the file's turn.
- **With the damage filter** every file is a unit, FASTA and VCF included: the filter is
  configuration, with no state that passes from one file to the next, and it no longer
  forces one process.
- **A run that is one unit** (one BAM; a FASTA from which `--sample-id` takes one record)
  starts no pool: the parent reads it.

**Order.** The parent hands out at most two units a worker ahead of the one it is giving,
across files, and gives each file's progress lines, warnings and rows in the order of the
command line. A FASTA's or a split VCF's opening lines ("Processing:", the file's notes)
are the parent's, said when the file's turn comes; a whole file's come back from its worker.
Nothing in a call depends on the samples before it (155 records reversed and shuffled: 0
rows differ), and only the parent writes output.

**Errors.**

- A record that cannot be read fails that record, in the worker, as before.
- A file that cannot be read gives its one failed row. A gzip FASTA that is damaged is such
  a file **on any number of workers**: `file_notes` reads the whole file before the first
  record is classified, so there is one failed row and no call (the first draft of this
  design said the rows before the damage were kept; they are not, with one worker either).
- If the second pass over a FASTA raises where the first did not (the file changed), the
  records read before it are classified and given, then the file's failed row, as with one
  worker. The tests inject this.
- **A worker that stops** breaks the pool for every unit it holds, and the pool cannot say
  which unit the worker had. The file whose unit the parent was waiting for ends with a
  failed row ("a worker process stopped; the samples after the first N were not
  classified", or "the file was not classified" for a whole file), its earlier rows kept.
  **The files after it are not failed**: the parent starts a new pool and hands it their
  units that had no answer yet. (As R3 shipped: a killed worker in the first of two VCFs
  stopped the first at 1,024 samples and gave all 2,534 rows of the second.) The exit code
  is 1. If the new pool breaks too, the next file in hand fails the same way, so a run
  ends; it does not loop.
- `pool.submit` raises `BrokenProcessPool` itself once the pool is broken; that is the
  same failure, met earlier (fixed for the shipped VCF path in the commit before R27).
- Ctrl-C: the rows given are kept and the run ends at the file in hand, as before.

**`--debug`.** A traceback made in a worker comes back as its lines. For an error raised
while the parent reads (a FASTA's second pass) or raised in a worker's own frame, the
frames named differ from a one-worker run's; the error's last line and every other line
are the same. The tests compare `--debug` stderr without the frames, as R3's do.

**Environment.** Spawned workers inherit the environment, so `EVEHAP_SCORER`,
`EVEHAP_FASTA` and `EVEHAP_VCF` choose the same engines in them. Standard input is not an
input (`not_a_file` refuses a pipe), with or without workers. The Python API
(`evehap.classify`) and the pipelines are unchanged: one process.

**Memory.** About 205 MB a worker and about 90 MB for the parent, measured on a laptop
(490 to 530 MB on 2 workers, 863 to 1,025 MB on 4, the 2,534-record FASTA). The default
stays 1 (decided by the owner, 2027-01-01; TASKS.md R27).

**Proof** is in TASKS.md under R27: 1 worker against 2 and 4 on the TSV, the JSON, stderr
and the exit code, and the planted faults.

## R28: an HSD file's rows

Built 2027-01-01 (owner, R-292) on R27, with its machinery. On the VM at `353f0a6` an HSD
file of 2,534 rows took 25.38 s on 1 worker and 25.58 s on 4, since a file was one unit;
the same rows cut by hand into 44 files took 9.34 s on 4 workers and 5.89 s on 20.

**Units.** An HSD file of two or more samples to report is split as a FASTA is. The parent
reads it as one process does (`HSDAdapter.chosen_rows`): one pass for the ids, since an id
on two rows fails both and `--sample-id` must be found, and a second, a line at a time as
the units are handed out, for the rows. A row goes to a worker as its id, its columns'
text (range, haplogroup, polymorphisms) and its error if its id is repeated; the worker
reads the polymorphisms and classifies (`workers.hsd_unit`, `HSDAdapter.sample`). **No
worker opens a file that is split.** The unit size is the FASTA's rule (`unit_records`: 32
rows at most, a sixteenth of the file a four workers), and a unit is closed at
`UNIT_BASES` characters of range and polymorphisms, which no real row comes near.

What is not a sample is the parent's, as before: blank lines, comment lines, a header as
the first other line. A file of one row, or one that cannot be read (no samples, no such
`--sample-id`), is one unit: with a single input file the parent reads it and no pool is
started; among several files a worker reads it whole, as it does a BAM, with the code of
a one-worker run. With the damage filter every file is one unit, as in R27.

**Warnings.** An HSD file has no note of its own (`file_notes` is empty). A row's note
(the polymorphisms its line skipped) travels with the row's answer and the parent says it
in the row's place; the file's "Processing:" line is the parent's.

**Several HSD files** share the run's one pool: the units of one file follow the units of
the one before it, at most two units a worker handed out ahead across files, and each
file's rows are given in the order of the command line.

**Start-up, measured.** A worker costs about 1 s of CPU to start on a laptop (imports and
the classifier's tables), and the parent starts workers one after another: the classifier
(1.4 MB) is written down each worker's pipe, and the write waits for that worker's
interpreter to start, about 0.13 s a worker. So past the point where a worker's share of
the work is less than its start-up, more workers make a run slower: on the VM 44 workers
were slower than 20 for a FASTA (10.57 s against 8.18 s). TASKS.md R28 has the figures
and a change proposed, not built.

## R29: a worker is handed the classifier in a file

(Since R30's review the file has no name and a worker is given its open descriptor: "R30,
after its review" at the end overrides what this section says of the file's name, its
directory, its removal and what a signal leaves.)

Built 2027-01-01 (owner, R-295: "yes, build the start-up fix"), as
`evehap/worker_handover.py`. On the VM (44 cores, 2,534 samples, at `21e6e63`) a FASTA took
16.20 s on 4 workers, 7.83 s on 20 and 10.19 s on 44, and an HSD 7.41, 5.57 and 6.58 s: 44
slower than 20.

**What was slow.** A pool sends a new worker its start-up arguments down a pipe and the
parent waits for the write. The classifier (1.4 MB) was one of them and a pipe holds 64
KiB, so each `submit` that started a worker waited for that worker's interpreter to start
and read: 0.10 to 0.25 s a worker on a laptop, one after another, 1.3 to 2.9 s for 16.

**What is done.** The parent writes the classifier once to a file and sends each worker
the path and the SHA-256 of the bytes; the worker reads it when it starts. The first 16
submits take 0.03 to 0.06 s.

**The file is unpickled, so it is the run's alone.** It is made with `mkstemp` (a name
that cannot be guessed, opened exclusively, mode 0600) inside a directory made with
`mkdtemp` (mode 0700) for that pool. A worker loads nothing whose digest is not the one it
was sent: not another file at the path, not one cut short, not an earlier pool's. The
directory is removed when the pool ends (done, a worker killed, the pool broken, Ctrl-C,
an exception in the parent), and a pool made after a break writes its own.

**What a signal leaves.** (Since R30, below, the workers of a parent killed alone remove
the file and end; what follows holds where no worker is left to do it, as when the whole
process group is killed.) A parent ended by a signal other than Ctrl-C (SIGTERM, SIGHUP,
SIGKILL) removes nothing: the directory `evehap-workers-*` and its file stay in the
temporary directory, about 1.4 MB, mode 0600, the tree's data (and the path of the weights
file) and no sample's. Seen in the review's challenge: SIGTERM and SIGHUP, to the parent
or to its process group, 4 workers; the base left nothing, having no file. Signal handlers
were proposed and not taken: with SIGHUP ignored, as `nohup` leaves it, a run finishes and
writes its output today, and with a handler it stopped with exit 129 and none; the parent
would exit 143 where it now dies by the signal; and the pool is reached from the Python
API, whose caller's process a handler would change. Removing the file once every worker
has read it needs a channel the pool does not have, and a kill in the first second would
still leave it. The temporary directory is Python's: the current directory when no other
can be written to, so the file can be made there (private, checked and removed all the
same). R30 is the task for the older fault beside this one: workers left running when the
parent alone is killed.

**No file can be written** (no temporary directory that can be written to, a full disk):
the bytes go down the pipe as before. The run is the same and its start slower; nothing is
said, since a run's stderr must not depend on the hand-over.

**Start method.** Workers are started with `spawn` on Linux and on macOS alike
(`workers.START_METHOD`; why, under "Design" above). The hand-over does not depend on it:
a test runs the command with `fork` as well.

**Alternatives not taken.**

- *The pool's `initializer` and `initargs`:* that is the hand-over that was slow. Under
  `spawn` the arguments are pickled into the bytes written to the worker's pipe when it is
  started, which is at `submit`; there is no later, unwaited moment to send them.
- *Each worker builds the classifier from the tree's path:* it gets most of the gain, and
  was not taken for what it adds, not for its cost. The cost is small: about 0.1 s of CPU
  a worker to build from the path (0.09 to 0.13 s over six kinds of tree), against 0.01
  to 0.05 s to unpickle. (This section first said "about 1 s"; that was wrong.) The
  challenge built it and timed the 2,534-row HSD on rcrs, median seconds: 8 workers, base
  4.02, the file 2.61, the path 2.75; 16 workers, 4.46, 3.27, 3.45; and 3,308 rows on 1
  worker against 3, 0 differ. The reasons that stand for the file: the path is a recipe
  (tree and weights with their checksums, root, method, `top_n`, the loader's warnings
  silenced) that must be kept in step with the parent, so that any later option that
  alters the classifier and is left out of it changes calls on workers only; and a tree
  changed or removed while a run goes on breaks the workers, where the file holds what
  the parent hashed. For the path: no pickle on disk and nothing to clean up.
- *Shared memory (`multiprocessing.shared_memory`):* a name in a shared namespace, a
  resource tracker to satisfy on every exit path, and no gain over a file read once.
- *A file descriptor inherited by the workers:* not taken, on a reason that was false.
  This first said "`spawn` closes every descriptor but the ones multiprocessing itself
  passes". It does, and multiprocessing passes any descriptor pickled with
  `multiprocessing.reduction.DupFd` while a worker is being started (R30's review, which
  ran it). A file with no name, handed over so, would leave nothing after any kill.

**What is not fixed.** A worker still costs about 1 s of CPU to start (its interpreter,
its imports, the classifier's tables): 0.9 to 1.2 s on a laptop, measured as the CPU of a
run on N workers less that of one process, over N. More workers than cores do not make
a run faster. (The help first said so, and added "or than the run has seconds of
work"; that was false and is gone: 400 HSD rows took 2.24 s on 1 worker and 1.33 s on 8.)
A cap on the
workers started was considered and not built: it would change what `--workers N` does,
and the number of real cores is not to be had from the standard library (TASKS.md R29).

**Measured on the VM at `e381520`** (44 cores, 2,534 samples, rcrs, median of 3; memory is
the proportional set size summed over the processes, about 150 MB a worker):

| Workers | FASTA, 2,534 records | One HSD file, 2,534 rows | Memory, FASTA, all processes |
|---|---|---|---|
| 1 | 51.86 s | 19.98 s | 162 MB |
| 4 | 15.85 s | 7.22 s | 650 MB |
| 8 | 9.91 s | 5.21 s | 1.2 GB |
| 20 | 6.58 s | 4.00 s | 2.9 GB |
| 44 | 7.97 s | 5.74 s | 6.3 GB |

All 50 outputs were the same bytes and no file was left behind. 44 workers are still
slower than 20 (before R29, at `21e6e63`: FASTA 16.20 s on 4, 7.83 s on 20, 10.19 s on
44; HSD 7.41, 5.57, 6.58 s), and 4 to 8 give most of the gain. So the help tells a user
not to reach for every core, with this figure and no formula: only this machine and this
size of file were measured. The laptop's "about 205 MB a worker" above was resident size,
which counts shared pages once for every process.

## R30: a worker ends when its parent is gone

(The watch stands as written here. The removal of the hand-over file by the workers,
step 3 and "Who removes the hand-over file", was built and then taken out: "R30, after
its review" below.)

Designed 2027-01-02 (owner, R-316: "fix R30 for 2.0.0"), before the code. Built as
`evehap/worker_parent.py`.

**The fault, seen again first.** On a Mac at `3545be0`, the 2,534-record FASTA on 4
workers, the parent alone sent each signal 1.5 s after its fourth worker started
(`/tmp/r30/repro.py`):

| Signal to the parent | Parent ends | Still alive 20 s later | Left in the temporary directory |
|---|---|---|---|
| SIGKILL | by the signal | 4 workers and the pool's resource tracker | the directory and its file |
| SIGTERM | by the signal | the same 5 | the same |
| SIGHUP | by the signal | the same 5 | the same |

The workers are not working: each waits for a unit on a queue whose writing end it also
holds, so the queue never closes. They stay until the machine is restarted, at about 150 MB
each.

**Why the parent cannot do it.** SIGKILL cannot be caught. Handlers for the others were
turned down in R29: they stop a run under `nohup`, change the exit status a caller sees and
change the process of a caller of the Python API. So each worker notices for itself.

**The mechanism.** `multiprocessing` already gives every worker one end of a pipe whose
other end only its parent holds: `multiprocessing.parent_process().sentinel`. The kernel
closes the parent's end when the parent ends, however it ends, and the worker's end then
reads as closed. A worker starts one daemon thread when it starts (first thing in
`workers._start`, before it reads the classifier), and the thread:

1. waits on the sentinel (`multiprocessing.connection.wait`). It sleeps in the kernel
   until the pipe closes: no timer, no polling, no lock taken;
2. then waits until `os.getppid()` is no longer the parent's process id, looking every
   0.05 s. A kernel closes a dying process's files before it hands its children to another
   parent, so the two do not happen at once. A closed pipe with the parent still there is
   not proof of death (the parent's `Process` object was collected); the thread then goes
   on looking and does nothing else;
3. removes the hand-over file if it is the run's (below) and ends the process with
   `os._exit(1)`.

No signal is sent, caught or ignored, so nothing depends on the terminal, the session or
the process group: the same under `nohup`, under `setsid`, with stdin closed, and when
the parent's own parent is process 1. It is the same code on macOS and Linux.
`prctl(PR_SET_PDEATHSIG)` is Linux alone, and is tied to the thread that started the
worker, not the process.

**Process ids used again.** The thread never asks whether a process id is alive, which
another process could answer for. It asks who its own parent is, and the kernel answers
that for this process alone. An orphan's parent becomes process 1 or a subreaper, each of
which was there before the parent died and so has another id.

**What a worker does then.** It ends at once with `os._exit(1)`: no clean-up handlers, no
unit finished. A worker writes no output and prints nothing (its rows and its stderr text
go back to the parent), so nothing is half written; what it held of a unit is lost with
the run, as the parent's own rows are. Nobody reads the exit status of an orphan; 1 says
it did not end well. The thread needs the interpreter's lock to run step 2, so a worker
inside one long call that holds it (a C library) ends when that call returns.

**Who removes the hand-over file.** Every worker that has proved its parent dead (step 2)
tries, and it does not matter which gets there first. It removes only what it can check:

- the directory, by `lstat`, is a directory and not a link, is the user's own, has the
  permission bits 0700 (a setgid bit taken from the directory it was made in is not
  looked at: R30's review found a worker leaving the file in group scratch at 02770 on
  Linux) and a name that starts `evehap-workers-`;
- the file at the path it was sent has the SHA-256 it was sent (R29's rule, the same
  function). It is then unlinked, and the directory removed with `rmdir`, which removes
  nothing that is not empty.

A file that is not there was removed by another worker; the directory is still tried. A
file that fails the check is left with its directory. A worker that had not yet read the
file when another removed it fails to start, which is right: its parent is dead.

**The bound.** A worker that has started ends, and the file is gone, within **10 s** of
the parent's death; the tests hold the command to that for each signal. What is expected
is far less: the wake-up is immediate and step 2 adds at most a few times 0.05 s (see
"Measured" below). The 10 s is room for a loaded machine and for a long call that holds the lock. A
worker still starting (about 1 s of imports) ends when it reaches `_start`, or sooner if
the parent died before it wrote the worker's start-up data. The resource tracker ends by
itself when the last worker has.

**An ordinary run pays** one thread a worker, asleep for the whole run. Starting it took
0.03 to 0.2 ms on a laptop (4 to 9 ms for the first thread of a process on a busy one),
once a worker, against the second a worker takes to start. It holds no lock and wakes
once, when the parent ends. At a normal end the parent
stops its workers as before (`_running_pool`); a worker that wakes first finds the
directory already removed and ends a moment early with nothing to do. Ctrl-C, a killed
worker and a broken pool go as before: exit codes, rows and stderr are unchanged, and the
tests compare the bytes.

**Threads, `spawn` and the extension.** The thread is started in the worker, after it is
spawned, so no process is forked with it running (under `fork`, in the one test that sets
it, each worker is forked before its `_start` runs). It calls nothing in `evehap._core`,
htslib or an aligner, and shares no data with the worker's main thread. Workers already
run threads of the package's own (`evehap/adapters/htslib_quiet.py`). Under `fork` a
later worker inherits the parent's end of an earlier worker's pipe, so the workers end
last started first, each a moment after the one before.

**An in-process pool** (the tests' stand-in, a caller that runs `_start` itself) has no
`parent_process()`: no thread is started.

**If the thread cannot wait** (the sentinel is not a descriptor that can be waited on) it
ends and the worker is as it was before R30. It says nothing: a run's stderr must not
depend on it.

**Not covered.**

- The parent and every worker killed at once (a signal to the process group, the machine
  going down, the out-of-memory killer taking all): nothing is left running, and the
  directory and file stay, as R29 says. This is the ordinary kill, not the rare one:
  `timeout` (without `--foreground`) and a closed terminal signal the whole group, seen
  in R30's review, and each left the file.
- The parent killed before any worker has started, or after the last one ended: no
  worker, and the file stays.
- A parent that is stopped (SIGSTOP, a debugger) is alive: the workers wait, as they
  should. Killed later, they end then.
- A worker that is itself stopped, or in a call that never returns, does not end.
- What a worker was in the middle of: a CRAM read without a reference can leave its
  `evehap-no-ref-*` directory (`evehap/adapters/alignments.py`), as one process killed
  there does.
- The pool's resource tracker is Python's process, not a worker. It ends when the last
  worker has; as it does it removes the semaphores the killed parent left and Python
  warns of them on the run's stderr, one line ("resource_tracker: There appear to be 5
  leaked semaphore objects to clean up at shutdown"). If that stderr is a pipe that is
  full and no one reads, the tracker waits in its write until the pipe is read or
  closed (seen in the tests, which hold a run by just such a pipe).
- Windows is not tested (eveHap runs on macOS and Linux). There the sentinel is a process
  handle and the same code should hold.
- The `forkserver` start method, which eveHap does not use: a worker's parent is then the
  fork server, so step 2 passes at once and the sentinel alone decides.

**Measured, as built** (2027-01-02, a Mac, 16 logical cores, load 12 to 40; the same
script as the table at the top, the parent alone signalled 1.5 s after its fourth worker
started, then looked at until nothing was left):

| Signal to the parent | FASTA, 2,534 records: all 5 children ended and the directory gone after | HSD, 2,534 rows |
|---|---|---|
| SIGKILL | 0.09 s | 0.03 s |
| SIGTERM | 0.10 s | 0.05 s |
| SIGHUP | 0.09 s | 0.05 s |

The times include the look itself (a `ps` a child). While one aligned FASTA record after
another was classified, a second thread in the same process never waited more than 0.05 s
for the interpreter, so a worker in the middle of a unit ends about as fast as an idle
one. An unkilled run is the same bytes as at `3545be0` on 1 and 4 workers (the FASTA and
the HSD, 6 runs against the base's one-worker run, 0 differ), and 4 workers took, base
and branch alternated, 9.49, 9.49, 8.44 s against 10.77, 8.75, 8.33 s for the FASTA and
4.28, 3.86, 4.98 s against 3.88, 4.01, 4.28 s for the HSD: no difference to be seen on a
busy laptop. Linux is left for the VM (TASKS.md R30).

## R30, after its review: the hand-over by descriptor

Built 2027-01-02, as its own commit, from the review and the challenge of R30
(`/tmp/r30-review/report.md`, `/tmp/r30-challenge/report.md`; the challenge ran a version
of it). It overrides R29 and R30 above where they differ.

**Why.** R29 turned a descriptor down because "`spawn` closes every descriptor but the
ones multiprocessing itself passes". That is so, and multiprocessing passes any
descriptor pickled with `multiprocessing.reduction.DupFd` while a worker is being
started: it is how a `Pipe` connection is sent to a new process. And the kill that
leaves R29's file is the ordinary one: `timeout` and a closed terminal signal the whole
process group, the workers die with the parent, and no worker is left to remove
anything. On the file version each group kill tried left `evehap-workers-*`.

**What is done** (`evehap/worker_handover.py`). The parent writes the classifier once
to `tempfile.TemporaryFile`: a file with no name (on Linux made without one, `O_TMPFILE`;
on macOS made with a random name, mode 0600, and unlinked in the same call). It hands
the pool an `Opened`: the descriptor's number, the size, the SHA-256.

- *Under `spawn`*, `Opened.__reduce__` runs as the new worker's start-up data is
  pickled: it names the descriptor to `DupFd`, so the worker is started with it open,
  and what goes down the pipe is three small values. In the worker the unpickling
  itself reads the bytes (`os.pread`, since the workers share the one file and its one
  offset), checks the digest, closes the descriptor and gives `workers._start` plain
  bytes.
- *Under `fork`* nothing is pickled: the worker has the parent's descriptors, is given
  the `Opened` itself and reads from the same descriptor in `_start`.
- *Pickled at any other time* it raises: with no worker being started Python would
  start a thread that serves the descriptor to whoever connects.

**Nothing is left, however the run ends.** A file with no name is gone when the last
process that has it open is. There is nothing in the temporary directory at any time, so
nothing for a kill to leave and nothing for a worker to remove:
`worker_handover.remove_as_a_worker` and `_is_the_run_s`, their checks (owner, mode, the
setgid case, the name, `rmdir`) and their tests are gone, and the watching thread only
ends the process. What can be left: on macOS, a kill in the instant between the file's
making and its unlinking (about 0.1 ms) leaves an empty file with a random name.

**The digest stays.** With no name there is no path for another process to put a file
at, which was what the digest was for. It now turns a mix-up of descriptor numbers, or a
file cut short, into a refusal: a worker loads nothing that does not have the digest,
and the run fails.

**Lifetime.** Workers are started as units are submitted, always while the pool's
hand-over is open. A pool does not replace a worker that died: it breaks, and the run
makes a new pool with a hand-over of its own. The descriptor costs the parent one open
file. A spawned worker has one for the moment it starts: it reads the bytes as its
start-up data is unpickled, before `workers._start` runs, and closes it. A forked worker
has the parent's descriptor with all the parent's others, reads from it in `_start` and
keeps it for its life, so under `fork` the file lasts until the last worker has ended.
Every read is by position (`os.pread`): the offset is the one thing the processes share,
and a test holds that reading leaves it where it was.

**The fallback is R29's.** Where the file cannot be made or written whole (no
temporary directory that can be written to, a full disk) the bytes go down the pipe,
and nothing is said. The same where a descriptor cannot be passed: on Windows, where
neither `DupFd` nor `os.pread` exists (by reading; not run there), and on a Python
whose `multiprocessing.reduction` has no `DupFd` (tested by taking it away), so that on
a later Python that drops it eveHap's own hand-over is slower at its start and does not
fail. (Python 3.11 to 3.15 send a pool's own pipes to a worker through `DupFd` too: with
the attribute deleted outright no pool starts at all, eveHap's doing or not. Run with
only eveHap finding it gone, the 2,534-row HSD on 2 workers was the one-worker run's
bytes.) The bytes sent so
carry no digest, as before R29. That is acceptable: they go down the pipe
`multiprocessing` makes between the parent and that one worker, with the rest of the
worker's start-up data, which is unpickled all the same; no other process can write to
it, and there is no path or descriptor number that could come to mean something else,
which is what the digest is for.

**How private is `DupFd`.** It is in `multiprocessing.reduction.__all__` and not in the
library's documentation. The challenge found it, the `spawn` code behind it and
`reduce_connection` the same in Python 3.11 to 3.15; the documented sending of a
connection to a new process goes through it. If it were dropped, the bytes go down
the pipe (the fallback above). If it stayed and changed what it does, `--workers` would
fail at its first worker, and the kill and equality tests would show it on each Python
in CI.

**Not covered,** as R30 above but for the file: a stopped parent, a worker that is
stopped or in a call that never returns, the CRAM `evehap-no-ref-*` directory, the
resource tracker's line and its wait on a full pipe, `forkserver`. A temporary
directory on a file system that cannot unlink an open file (some network mounts keep a
`.nfs*` name until it is closed) was not tried.

**Measured** (2027-01-02; Linux is `devnuc`, x86-64, 12 cores, Python 3.12, busy with
other work at a load of about 11; the Mac is the laptop, Python 3.15). The 2,534-record
FASTA on 4 workers, killed 1.5 s after its last worker started; "the file" is the commit
before this one:

| Kill | Linux, the file | Linux, the descriptor | Mac, the descriptor |
|---|---|---|---|
| SIGKILL, SIGTERM, SIGHUP to the parent alone | nothing left, 3 of 3 | nothing left, 3 of 3 | nothing left, 3 of 3 |
| SIGKILL, SIGTERM, SIGHUP to the process group | the directory and file left, 3 of 3 | nothing left, 3 of 3 | nothing left, 3 of 3 |
| `timeout 4` | the directory and file left | nothing left | not run |
| `timeout --foreground 4` (the parent alone) | nothing left | nothing left | not run |

No process was left in any of them. Where nothing was left it was so 0.02 to 0.28 s
after the signal.

Unkilled runs against `3545be0` on Linux, 1, 2 and 4 workers, each against the base's
one-worker run (TSV, JSON, stdout, stderr, exit code): the 2,534-row HSD, the
2,534-record FASTA, a made-up VCF of 1,046 samples and the two fixture BAMs in one run;
20 runs, 30,580 rows, 0 differ.

Starting workers is no slower. The parent's time in its first N submits (R29's measure),
on Linux, the file and the descriptor alternated, median of 5:

| Input, workers | The file | The descriptor | Whole run, the file | the descriptor |
|---|---|---|---|---|
| HSD, 4 | 0.009 s | 0.014 s | 20.7 s | 17.6 s |
| HSD, 8 | 0.030 s | 0.032 s | 18.4 s | 18.6 s |
| HSD, 12 | 0.049 s | 0.044 s | 18.4 s | 18.4 s |
| FASTA, 4 | 0.010 s | 0.011 s | 46.1 s | 44.3 s |
| FASTA, 8 | 0.035 s | 0.037 s | 41.7 s | 41.5 s |
| FASTA, 12 | 0.078 s | 0.055 s | 40.6 s | 40.1 s |

Before R29 those submits took 0.4 to 1.2 s for 4 workers and 0.9 to 1.2 s for 8 (a
laptop). The whole-run times say only that the two are alike: the box was busy, which is
why more workers did not help there.
