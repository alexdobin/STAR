#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python=${SGA_PYTHON:-python3}
decoder=../../scripts/soloSavedAlignments.py
work=$(mktemp -d /tmp/soloAlignOut-test.XXXXXX)
trap 'rm -rf "$work"' EXIT
case_name=build
trap 'echo "FAIL $case_name" >&2' ERR
make encodeTest
for case_name in basic negDelta multi refBytes2 nAlign50 empty groupBins tempfull abandon varint32; do
    ./encodeTest "$case_name" "$work/$case_name.sga" "$work/$case_name.expected" > "$work/$case_name.stdout"
    if [[ $case_name != groupBins && $case_name != tempfull && $case_name != abandon && $case_name != varint32 ]]; then
        "$python" "$decoder" reads "$work/$case_name.sga" > "$work/$case_name.actual"
        diff -u <(LC_ALL=C sort "$work/$case_name.expected") <(LC_ALL=C sort "$work/$case_name.actual")
        diff -u "$work/$case_name.expected" "$work/$case_name.stdout"
        "$python" "$decoder" check "$work/$case_name.sga"
    fi
    echo "PASS $case_name"
done
case_name=stats
"$python" "$decoder" stats "$work/multi.sga"
echo "PASS $case_name"
"$python" - "$work" <<'PY'
import pathlib, struct, sys
p = pathlib.Path(sys.argv[1])
good = (p / 'basic.sga').read_bytes()
b = 24 + struct.unpack_from('<Q', good, 16)[0]
for name in ['truncated', 'flipped', 'magic', 'version', 'missing7']:
    data = bytearray(good)
    if name == 'truncated': data = data[:-1]
    elif name == 'flipped': data[b + 64 + 16*24 + 8] ^= 1
    elif name == 'magic': data[0] ^= 1
    elif name == 'version': struct.pack_into('<I', data, 8, 2)
    else: struct.pack_into('<I', data, b + 64 + 7*24, 16)
    (p / (name + '.sga')).write_bytes(data)
PY
for case_name in truncated flipped magic version missing7 abandon; do
    if "$python" "$decoder" check "$work/$case_name.sga" > "$work/error" 2>&1; then
        echo "FAIL $case_name: corrupt file accepted" >&2; exit 1
    fi
    echo "PASS $case_name (rejected)"
done
case_name=structural_and_cli
"$python" - "$work" "$decoder" <<'PY'
import copy, hashlib, importlib.util, json, pathlib, struct, subprocess, sys
import zstandard as zstd
sys.dont_write_bytecode = True
p = pathlib.Path(sys.argv[1])
spec = importlib.util.spec_from_file_location('decoder', sys.argv[2])
decoder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(decoder)
with (p / 'basic.sga').open('rb') as f:
    reader = decoder.Reader(f)
    header = reader.header
    blocks = list(reader.blocks())
raw_blocks = [[zstd.ZstdDecompressor().decompress(c) if c else b'' for c in b['compressed']] for b in blocks]
assert raw_blocks[1][12] == b'10M\n5S10M2I3D1000N20M\n20M\n2M\n', 'CIGAR frequency/tie ranking'
assert all(not raw[3] and not raw[4] for raw in raw_blocks), 'single-run columns'
# Inspect the actual raw delta column: the second-rank alignment falls from
# 4 billion to 200, requiring signed 64-bit arithmetic before zigzag.
with (p / 'negDelta.sga').open('rb') as f:
    block = next(decoder.Reader(f).blocks())
deltas = decoder.varints(zstd.ZstdDecompressor().decompress(block['compressed'][10]), 64)
assert [int(v) for v in deltas] == [7999999800, 2, 7999999599], 'signed start deltas'
# Independently check LEB128 limits, including the full unsigned 64-bit range.
assert decoder.varints(b'\xff' * 9 + b'\x01', 64).tolist() == [(1 << 64) - 1]
for data, bits in [(b'\x80', 64), (b'\x80'*10+b'\0', 64),
                   (b'\xff'*9+b'\x02', 64), (b'\x80'*4+b'\x10', 32)]:
    try:
        decoder.varints(data, bits)
    except ValueError:
        pass
    else:
        raise AssertionError('invalid varint accepted')

def write_file(path, h, columns, block_list):
    encoded = json.dumps(h).encode()
    data = bytearray(struct.pack('<8sIIQ', decoder.MAGIC, 1, 0, len(encoded)) + encoded)
    index = []
    compressor = zstd.ZstdCompressor(level=1, write_checksum=True, write_content_size=True)
    for raw, b in zip(columns, block_list):
        compressed = [compressor.compress(c) if c else b'' for c in raw]
        ncb, nu, ng, nr, na, nm = b['counts']
        block = struct.pack('<4s5I5Q', b'SGAB', 16, ncb, b['first'], b['last'], 0, nu, ng, nr, na, nm)
        block += b''.join(struct.pack('<IIQQ', i, 0, len(compressed[i]), len(raw[i])) for i in range(16))
        block += b''.join(compressed)
        index.append((len(data), len(block), b['first'], b['last'], nr))
        data += block
    index_offset = len(data)
    data += struct.pack('<4sIQ', b'SGAI', 0, len(index))
    data += b''.join(struct.pack('<QQIIQ', *entry) for entry in index)
    data += struct.pack('<Q8s', index_offset, decoder.MAGIC)
    path.write_bytes(data)

def cli(command, path, *args, good=True):
    result = subprocess.run([sys.executable, sys.argv[2], command, str(path), *map(str, args)], capture_output=True, text=True)
    assert result.returncode == (0 if good else 1), result.stdout + result.stderr
    return result.stdout

# Corrupt decompressed values, but recompress with valid checksums so these
# exercise the structural checks, not just zstd corruption detection.
for name, col, data in [('varint32', 0, b'\x80'*4+b'\x10'),
                        ('varint64', 10, b'\xff'*9+b'\x02'),
                        ('varint11', 10, b'\x80'*10+b'\0'),
                        ('trailingStart', 9, raw_blocks[0][9]+b'\0'*4),
                        ('trailingCB', 0, raw_blocks[0][0]+b'\0'),
                        ('badStrand', 8, b'\x02'+raw_blocks[0][8][1:]),
                        ('badCigarId', 11, b'\x7f'+raw_blocks[0][11][1:]),
                        ('badMismatch', 15, b'\0'+raw_blocks[0][15][1:]),
                        ('referenceSpan', 9, struct.pack('<I', (1 << 32)-100)+raw_blocks[0][9][4:]),
                        ('mismatchSoftClip', 14, b'\x04'+raw_blocks[0][14][1:]),
                        ('mismatchInsertion', 14, b'\x0f'+raw_blocks[0][14][1:]),
                        ('mismatchPastRead', 14, b'\x25'+raw_blocks[0][14][1:])]:
    columns = copy.deepcopy(raw_blocks)
    columns[0][col] = data
    path = p / (name + '.sga')
    write_file(path, header, columns, blocks)
    cli('check', path, good=False)
    print('PASS ' + name + ' (rejected)')
changed = copy.deepcopy(blocks)
changed[0]['counts'] = (changed[0]['counts'][0]+1,) + changed[0]['counts'][1:]
write_file(p/'counts.sga', header, raw_blocks, changed)
cli('check', p/'counts.sga', good=False)
print('PASS counts (rejected)')

# Test numeric sorting/deduplication, the checksum, and names against a
# separately transformed canonical expected file.
seqs = ['AAAA', 'AAAC', 'AAAG']
(p/'whitelist.txt').write_text('aaag AAAA\nAAAC\nAAAA\n')
h = copy.deepcopy(header)
h['solo']['cbLen'] = 4
fnv = 0xcbf29ce484222325
for byte in ('\n'.join(seqs)+'\n').encode():
    fnv = ((fnv ^ byte) * 0x100000001b3) & ((1 << 64)-1)
h['whitelist'] = {'size': 3, 'fnv1a64': f'{fnv:016x}'}
write_file(p/'whitelist.sga', h, raw_blocks, blocks)
cli('check', p/'whitelist.sga', '--whitelist', p/'whitelist.txt')
assert json.loads(cli('header', p/'whitelist.sga')) == h
expected = []
for line in (p/'basic.expected').read_text().splitlines():
    cb, umi, run, n, alignments = line.split('\t')
    alignments = '|'.join('chr'+aln for aln in alignments.split('|'))
    expected.append('\t'.join([seqs[int(cb)], umi, run, n, alignments]))
assert sorted(cli('reads', p/'whitelist.sga', '--whitelist', p/'whitelist.txt', '--names').splitlines()) == sorted(expected)
for key, value in [('size', 4), ('fnv1a64', '0000000000000000')]:
    bad = copy.deepcopy(h)
    bad['whitelist'][key] = value
    write_file(p/'badWhitelist.sga', bad, raw_blocks, blocks)
    cli('check', p/'badWhitelist.sga', '--whitelist', p/'whitelist.txt', good=False)
# Non-ACGT characters, read as STAR 2.7.11b reads them (ParametersSolo.cpp tests the return value of
# convertNuclStrToInt64 as a boolean): NAAC is skipped, AANG is AAAG, NNAG is AAAA (packing stops at
# the second N), ACNT is ACAT.
seqsN = ['AAAA', 'AAAC', 'AAAG', 'ACAT']
(p/'whitelistN.txt').write_text('NAAC AAAC\nAANG NNAG ACNT\n')
hN = copy.deepcopy(h)
fnv = 0xcbf29ce484222325
for byte in ('\n'.join(seqsN)+'\n').encode():
    fnv = ((fnv ^ byte) * 0x100000001b3) & ((1 << 64)-1)
hN['whitelist'] = {'size': 4, 'fnv1a64': f'{fnv:016x}'}
write_file(p/'whitelistN.sga', hN, raw_blocks, blocks)
cli('check', p/'whitelistN.sga', '--whitelist', p/'whitelistN.txt')
# STAR stops on a sequence of the wrong length; skipping it would rebuild whitelist.sga's list.
(p/'whitelistLen.txt').write_text('aaag AAAA\nAAAC\nAAAA\nAAA\n')
cli('check', p/'whitelist.sga', '--whitelist', p/'whitelistLen.txt', good=False)
actual = cli('reads', p/'multi.sga', '--names').splitlines()
for line in actual:
    assert line.split('\t')[2] in ('0', 'B', 'C') and 'chr0,' in line
for line, b in zip(cli('blocks', p/'basic.sga').splitlines(), blocks):
    number, first, last, reads, digest = line.split('\t')
    assert (int(number), int(first), int(last), int(reads), digest) == (b['number'], b['first'], b['last'], b['counts'][3], b['sha256'])
print('PASS whitelist, names, header, blocks, dictionary, and varint boundaries')
PY
echo "PASS $case_name"
case_name=bam_comparison
"$python" - ../scripts/soloSavedAlignments_vsBAM.py <<'PY'
import collections, importlib.util, io, sys
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location('bam_comparison', sys.argv[1])
bam = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bam)
header = '@SQ\tSN:chr2\tLN:1000\n@SQ\tSN:chr1\tLN:1000\n'
def record(name, chrom='chr2', start=1, flag=0, cigar='1M', seq='A', md='1', nh=1,
           cb='AAAA', ub='UB:Z:AAAA', rg=None):
    fields = [name, str(flag), chrom, str(start), '255', cigar, '*', '0', '0', seq, '*',
              'NH:i:'+str(nh), 'MD:Z:'+md, 'UR:Z:ACGT']
    if cb is not None:
        fields.append('CB:Z:'+cb)
    if ub is not None:
        fields.append(ub)
    if rg is not None:
        fields.append('RG:Z:'+rg)
    return '\t'.join(fields)+'\n'
def convert(records):
    out = io.StringIO()
    coverage = collections.Counter({key: 0 for key in bam.COVERAGE})
    bam.convert(io.StringIO(header+records), out, coverage)
    return out.getvalue().splitlines(), coverage
complex_record = record('complex', flag=16, cigar='2S3M1I2M2D1M5N2M1S',
                        seq='AACGTTACGTNA', md='0A0A0A0N0N0^AC0N0N0A0', ub=None)
records = (record('multi', 'chr1', nh=2, rg='B') + complex_record
           + record('multi', 'chr2', nh=2, rg='B', flag=256)
           + record('noCB', cb=None) + record('dashCB', cb='-') + record('unmapped', flag=4))
lines, coverage = convert(records)
assert lines == [
    'AAAA\tACGT\t0\t1\tchr2,0,1,2S3M1I2M2D1M5N2M1S,2:1;3:2;4:3;6:4;7:5;8:6;9:7;10:8',
    'AAAA\tACGT\tB\t2\tchr2,0,0,1M,-|chr1,0,0,1M,-']
assert coverage == dict(reads=2, alignments=3, reverse_strand_alignments=1,
                       soft_clipped_alignments=1, alignments_with_I=1, alignments_with_D=1,
                       alignments_with_N=1, multimapping_reads=1, mismatches_code_1_3=3,
                       mismatches_code_4_7=4, mismatches_code_8=1, reads_without_UB_with_CB=1)
# CIGARs compare by their BAM integers, not their printed lexical order.
lines, _ = convert(record('order', cigar='10M', seq='A'*10, md='10', nh=2)
                   + record('order', cigar='2M', seq='AA', md='2', nh=2))
assert lines == ['AAAA\tACGT\t0\t2\tchr2,0,0,2M,-|chr2,0,0,10M,-']
# Identical QNAMEs from different runs must remain separate, even interleaved.
lines, _ = convert(record('shared', nh=2, rg='A') + record('shared', nh=2, rg='B')
                   + record('shared', nh=2, rg='A', start=2)
                   + record('shared', nh=2, rg='B', start=3))
assert len(lines) == 2 and [line.split('\t')[2] for line in lines] == ['A', 'B']
for bad in [record('incomplete', nh=2), record('extra')*2,
            record('different', nh=2)+record('different', nh=2, cb='CCCC'),
            record('badmd', md='2'), record('baddeletion', md='0^A0'),
            record('badseq', cigar='2M'), record('badnh', nh=0)]:
    try:
        convert(bad)
    except ValueError:
        pass
    else:
        raise AssertionError('invalid SAM accepted')
PY
echo "PASS $case_name"
