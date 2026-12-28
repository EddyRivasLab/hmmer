#! /usr/bin/env python3

# Integration test for chunked input in threaded searches (iss #353).
#
# Threaded phmmer reads the target database in chunks of raw input,
# which worker threads parse in parallel. Verify that this gives the
# same results as a serial search: for different numbers of threads
# and chunk sizes, for files and stdin, for awkward FASTA, and for the
# fallbacks to reading blocks of sequences (alignment formats,
# --restrictdb_n). Verify that the first parse error in the input is
# the one that's reported, with its line number if it's in the first
# chunk, and its byte offset if it isn't.
#
# Usage: i24-chunked-input.py <builddir> <srcdir> <tmppfx>
#   <builddir>: path to HMMER build dir. `phmmer` is <builddir>/src/phmmer
#   <srcdir>:   path to HMMER src dir.
#   <tmppfx>:   prefix we're allowed to use to create tmp files in current working dir.
#
import glob
import os
import re
import sys

if len(sys.argv) == 4: sys.path.insert(0, f'{sys.argv[2]}/easel/testsuite')
import esl_itest

progs_used = [ 'src/phmmer' ]
files_used = [ 'tutorial/HBB_HUMAN',
               'tutorial/globins45.fa',
               'tutorial/globins4.sto' ]

(builddir, srcdir, tmppfx) = esl_itest.getargs(sys.argv)
esl_itest.check_progs(builddir, progs_used)
esl_itest.check_files(srcdir,   files_used)

phmmer = f'{builddir}/src/phmmer'
query  = f'{srcdir}/tutorial/HBB_HUMAN'
db     = f'{srcdir}/tutorial/globins45.fa'
msadb  = f'{srcdir}/tutorial/globins4.sto'

# Chunked input is only used with threads; --cpu and --chunk don't
# exist without them.
with open(f'{builddir}/src/p7_config.h') as f:
    if not re.search(r'^#define HMMER_THREADS', f.read(), flags=re.MULTILINE):
        print('ok')
        sys.exit(0)

# search(): run phmmer on <target> with options <opts>, from a file,
# or piped to stdin if <stdin> is True. Return its hits table, without
# comment lines.
#
ntbl = 0
def search(opts, target, stdin=False):
    global ntbl
    ntbl += 1
    tbl = f'{tmppfx}.{ntbl}.tbl'
    if stdin: esl_itest.run_piped(f'cat {target}', f'{phmmer} --tblout {tbl} {opts} {query} -')
    else:     esl_itest.run(f'{phmmer} --tblout {tbl} {opts} {query} {target}')
    with open(tbl) as f:
        return [ line for line in f if not line.startswith('#') ]

# check_same(): search <target> with each of <optlist>, from a file
# and from stdin, and check that all the results are the same as a
# serial search. Options in <common> are used in all the searches,
# including the serial one. Return the results.
#
def check_same(target, optlist, do_stdin=True, common=''):
    expected = search(f'--cpu 0 {common}', target)
    for opts in optlist:
        if search(f'{opts} {common}', target) != expected:
            esl_itest.fail(f'results differ from serial search: {opts} {common} {target}')
        if do_stdin and search(f'{opts} {common}', target, stdin=True) != expected:
            esl_itest.fail(f'results differ from serial search: {opts} {common}, stdin {target}')
    return expected

optlist = [ '--cpu 1', '--cpu 4', '--cpu 4 --chunk 1', '--cpu 3 --chunk 200' ]

# 1. Same results for any number of threads and any chunk size,
#    reading from a file or from stdin.
hits = check_same(db, optlist)
if len(hits) != 45: esl_itest.fail(f'expected 45 hits, got {len(hits)}')

# 2. Fallbacks to reading blocks of sequences: an alignment format
#    can't be read in chunks; and --restrictdb_n needs to count
#    sequences as they're read.
check_same(msadb, optlist)
if len(check_same(db, optlist, do_stdin=False, common='--restrictdb_n 10')) != 10: esl_itest.fail('expected 10 hits with --restrictdb_n 10')

# 3. Awkward FASTA: blank lines between records, zero-length records,
#    a '>' in mid-line (which starts a new record), CRLF line ends,
#    and no newline at the end of the file.
#
with open(db) as f:
    dblines = f.read().splitlines()

awk = []
n   = 0
for line in dblines:
    if line.startswith('>'):
        n += 1
        s  = 0
        if n % 5 == 0: awk.append('')
        if n % 7 == 3: awk.append(f'>empty{n} zero-length')
    else:
        s += 1
        if n == 20 and s == 1: line += '>midline mid-line record'
    awk.append(line)

with open(f'{tmppfx}.awk1.fa', 'w', newline='') as f: f.write('\n'.join(awk) + '\n')
with open(f'{tmppfx}.awk2.fa', 'w', newline='') as f: f.write('\n'.join(awk))
with open(f'{tmppfx}.awk3.fa', 'w', newline='') as f: f.write('\r\n'.join(awk) + '\r\n')

expected = check_same(f'{tmppfx}.awk1.fa', optlist)
if len(expected) != 46:                                 esl_itest.fail(f'expected 46 hits in awkward FASTA, got {len(expected)}')
if not any(line.startswith('midline ') for line in expected): esl_itest.fail('expected a hit to mid-line record')

if check_same(f'{tmppfx}.awk2.fa', optlist) != expected: esl_itest.fail('awkward FASTA without final newline gave different results')

# stdin from run_piped() is text, which loses the \r's, so test CRLF from a file only.
if check_same(f'{tmppfx}.awk3.fa', optlist, do_stdin=False) != expected: esl_itest.fail('awkward FASTA with CRLF gave different results')

# 4. Parse errors. Put bad residues in the first sequence line of
#    record <badrec>, and also of record 40. The first error must be
#    the one that's reported, for any number of threads and chunk
#    size, from a file or stdin. Its location is reported as a line
#    number if it's in the first chunk: in a serial read, or with a
#    big enough chunk size, or in the first record. Otherwise, it's
#    reported as a 0-based byte offset in the input.
#
for badrec in [ 1, 12 ]:
    bad = []
    n   = 0
    for line in dblines:
        if line.startswith('>'):
            n += 1
            s  = 0
        else:
            s += 1
            if s == 1 and n == badrec: line = 'ACDE1FG'
            if s == 1 and n == 40:     line = 'ACDE2FG'
        bad.append(line)
    badtext = '\n'.join(bad) + '\n'
    with open(f'{tmppfx}.bad.fa', 'w', newline='') as f: f.write(badtext)

    badoff  = badtext.index('ACDE1FG') + 4            # 0-based byte offset of the bad '1'
    badline = badtext.count('\n', 0, badoff) + 1      # 1-based line number

    for opts in [ '--cpu 0', '--cpu 4', '--cpu 4 --chunk 1', '--cpu 3 --chunk 200' ]:
        if opts in [ '--cpu 0', '--cpu 4' ] or badrec == 1: where = f'at line: {badline}'      # first chunk (globins45 is < 1MB)
        else:                                               where = f'at byte offset: {badoff}'
        for stdin in [ False, True ]:
            if stdin: r = esl_itest.run_piped(f'cat {tmppfx}.bad.fa', f'{phmmer} {opts} {query} -', expect_success=False)
            else:     r = esl_itest.run(f'{phmmer} {opts} {query} {tmppfx}.bad.fa', expect_success=False)
            if not re.search(rf'illegal character 1 {where}$', r.stderr, flags=re.MULTILINE):
                esl_itest.fail(f'wrong error message for record {badrec}, {opts}, {"stdin" if stdin else "file"}: expected "...{where}", got:\n{r.stderr}')

for tmpfile in glob.glob(f'{tmppfx}.*'): os.remove(tmpfile)
print('ok')
