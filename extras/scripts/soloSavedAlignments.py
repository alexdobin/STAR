#!/usr/bin/env python3
"""Reference reader for STARsolo grouped alignments, format version 1.

Python >= 3.8; the only non-standard dependencies are numpy and zstandard.
Columns are decoded into numpy arrays once per block, including LEB128 values.
"""
import argparse
import hashlib
import json
import re
import struct
import sys

import numpy as np
import zstandard as zstd

MAGIC = b'STARsga\0'
COLUMNS = ('CB', 'CBnUMI', 'UMI', 'UMInGroup', 'run', 'nRead', 'nAlign',
           'ref', 'strand', 'startAbs', 'startDelta', 'cigar', 'cigarDict',
           'mmN', 'mmPos', 'mmSub')
FIELDS = {'barcode': (0, 1), 'UMI': (2,), 'reads per UMI': (3, 4, 5),
          'alignments per read': (6,), 'reference': (7,), 'strand': (8,),
          'start': (9, 10), 'CIGAR': (11, 12), 'mismatches': (13, 14, 15)}
U32_MAX = (1 << 32) - 1


def require(ok, message):
    if not ok:
        raise ValueError(message)


def varints(raw, bits=32):
    """Bounded unsigned LEB128, vectorised over values (not Python values)."""
    data = np.frombuffer(raw, dtype=np.uint8)
    if not len(data):
        return np.empty(0, dtype=np.uint64)
    require(data[-1] < 128, 'unterminated varint')
    ends = np.flatnonzero(data < 128)
    starts = np.empty_like(ends)
    starts[0] = 0
    starts[1:] = ends[:-1] + 1
    lengths = ends - starts + 1
    require(np.all(lengths <= 10), 'varint exceeds 10 bytes')
    require(np.all(data[ends[lengths == 10]] <= 1), 'varint exceeds 64 bits')
    values = (data[starts] & 127).astype(np.uint64)
    for byte in range(1, int(lengths.max())):
        active = np.flatnonzero(lengths > byte)
        values[active] |= (data[starts[active] + byte] & 127).astype(np.uint64) << np.uint64(7 * byte)
    if bits == 32:
        require(np.all(values <= U32_MAX), 'varint exceeds 32 bits')
    return values


def sequence(value, length):
    return ''.join('ACGT'[(value >> shift) & 3] for shift in range(2 * length - 2, -1, -2))


def whitelist(path, header):
    if not path:
        return None
    packed = set()
    length = header.get('solo', {}).get('cbLen')
    code = {c: i for i, c in enumerate(b'ACGT')}
    code.update({c: i for i, c in enumerate(b'acgt')})
    with open(path, 'rb') as stream:
        for line in stream:
            for token in line.split():  # whitespace-delimited bytes, as STAR's >> reads them
                if length is None:
                    length = len(token)
                require(len(token) == length, 'invalid whitelist sequence')
                # STAR 2.7.11b (ParametersSolo.cpp) tests convertNuclStrToInt64's return value, the
                # position of the non-ACGT character, as a boolean: a sequence is skipped only when its
                # one non-ACGT character is the first; one later non-ACGT character is packed as A;
                # packing stops at a second one, keeping the value of the characters before it.
                value, first = 0, -1
                for i, c in enumerate(token):
                    nt = code.get(c, 4)
                    if nt == 4:
                        if first >= 0:
                            first = -2
                            break
                        first, nt = i, 0
                    value = (value << 2) | nt
                if first != 0:
                    packed.add(value)
    require(packed, 'empty whitelist')
    sequences = [sequence(v, length) for v in sorted(packed)]
    h = 0xcbf29ce484222325
    for seq in sequences:
        for byte in (seq + '\n').encode('ascii'):
            h = ((h ^ byte) * 0x100000001b3) & ((1 << 64) - 1)
    metadata = header.get('whitelist', {})
    if 'size' in metadata:
        require(metadata['size'] == len(sequences), 'whitelist size mismatch')
    if 'fnv1a64' in metadata:
        require(metadata['fnv1a64'] == format(h, '016x'), 'whitelist fnv1a64 mismatch')
    return sequences


class Reader:
    def __init__(self, stream):
        self.stream = stream
        stream.seek(0, 2)
        self.size = stream.tell()
        require(self.size >= 56, 'truncated file')
        stream.seek(0)
        magic, version, flags, length = struct.unpack('<8sIIQ', self.read(24))
        require(magic == MAGIC, 'bad file magic')
        require(version == 1, 'unsupported format version (must be 1)')
        require(flags == 0, 'nonzero file flags')
        require(length <= self.size - 56, 'invalid header length')
        self.header = json.loads(self.read(length).decode('utf-8'))
        require(isinstance(self.header, dict), 'header must be a JSON object')
        require(self.header.get('formatVersion') == 1, 'invalid JSON formatVersion')
        require(self.header.get('format') == 'STARsolo grouped alignments', 'invalid JSON format')
        self.refs = self.header['genome']['references']
        self.runs = self.header['runs']
        self.umi_len = self.header['solo']['umiLen']
        self.ref_bytes = self.header['encoding']['refBytes']
        require(self.ref_bytes in (1, 2, 4), 'invalid refBytes')
        require(isinstance(self.umi_len, int) and 0 < self.umi_len <= 16, 'invalid umiLen')
        require(isinstance(self.refs, list) and self.refs, 'no references')
        require(all(isinstance(r, list) and len(r) == 2 and isinstance(r[0], str)
                    and isinstance(r[1], int) and r[1] > 0 for r in self.refs), 'invalid references')
        require(isinstance(self.runs, list) and self.runs and
                all(isinstance(r, dict) for r in self.runs), 'invalid runs')
        self.data_start = 24 + length
        stream.seek(self.size - 16)
        self.index_offset, magic = struct.unpack('<Q8s', self.read(16))
        require(magic == MAGIC, 'bad footer magic')
        require(self.data_start <= self.index_offset <= self.size - 32, 'invalid index offset')
        stream.seek(self.index_offset)
        magic, reserved, count = struct.unpack('<4sIQ', self.read(16))
        require(magic == b'SGAI' and reserved == 0, 'bad index header')
        require(count * 32 == self.size - 32 - self.index_offset, 'index length mismatch')
        self.index = [struct.unpack('<QQIIQ', self.read(32)) for _ in range(count)]
        offset, previous = self.data_start, -1
        for pos, size, first, last, reads in self.index:
            require(pos == offset and size >= 448 and pos + size <= self.index_offset,
                    'invalid block offset/size in index')
            require(previous < first <= last and reads > 0, 'invalid index barcode range/read count')
            offset += size
            previous = last
        require(offset == self.index_offset, 'gap between blocks and index')

    def read(self, size):
        data = self.stream.read(size)
        require(len(data) == size, 'truncated file')
        return data

    def blocks(self):
        for number, entry in enumerate(self.index):
            pos, size, first, last, reads = entry
            self.stream.seek(pos)
            header = self.read(64)
            magic, count, ncb, bfirst, blast, reserved, nu, ng, nr, na, nm = struct.unpack('<4s5I5Q', header)
            require(magic == b'SGAB' and reserved == 0, 'bad block header')
            require(16 <= count <= (size - 64) // 24, 'invalid column count')
            require((first, last, reads) == (bfirst, blast, nr), 'index/block mismatch')
            require(0 < ncb <= nu <= ng <= nr <= na and ncb <= last - first + 1, 'invalid block counts')
            table = self.read(count * 24)
            entries = list(struct.iter_unpack('<IIQQ', table))
            ids = [e[0] for e in entries]
            require(ids == sorted(set(ids)) and ids[:16] == list(range(16)), 'invalid column-id set/order')
            require(all(e[1] == 0 for e in entries), 'nonzero column reserved field')
            require(64 + count * 24 + sum(e[2] for e in entries) == size, 'block size mismatch')
            require(all((e[2] == 0) == (e[3] == 0) for e in entries), 'invalid empty column sizes')
            digest = hashlib.sha256(header + table)
            compressed = []
            for cid, _, packed, raw in entries:
                data = self.read(packed)
                digest.update(data)
                if cid < 16:
                    compressed.append(data)
            yield {'number': number, 'first': first, 'last': last,
                   'counts': (ncb, nu, ng, nr, na, nm), 'entries': entries[:16],
                   'compressed': compressed, 'sha256': digest.hexdigest()}

    def decode(self, block, emit=False, barcodes=None, names=False):
        raw = []
        # max_window_size is in bytes and binds only streaming reads; the check below covers decompress().
        decompressor = zstd.ZstdDecompressor(max_window_size=1 << 27)
        for (_, _, packed, size), data in zip(block['entries'], block['compressed']):
            if packed:
                params = zstd.get_frame_parameters(data)
                require(params.has_checksum and params.content_size == size, 'invalid zstd checksum/content-size flags')
                require(params.window_size <= 1 << 27, 'zstd window exceeds 2^27')
                column = decompressor.decompress(data, max_output_size=size, allow_extra_data=False)
                require(len(column) == size, 'decompressed column size mismatch')
                raw.append(column)
            else:
                raw.append(b'')
        c = [None] * 16
        for i in (0, 1, 2, 3, 4, 5, 6, 10, 11, 13, 14):
            c[i] = varints(raw[i], 64 if i == 10 else 32)
        for i, width in ((7, self.ref_bytes), (8, 1), (9, 4), (15, 1)):
            require(len(raw[i]) % width == 0, 'partial fixed-width column value')
            c[i] = np.frombuffer(raw[i], dtype='<u' + str(width))
        require(raw[12].endswith(b'\n'), 'unterminated CIGAR dictionary')
        dictionary = raw[12][:-1].decode('ascii').split('\n')
        require(len(set(dictionary)) == len(dictionary) and
                all(re.fullmatch(r'(?:[1-9][0-9]*[MIDNS])+', s) for s in dictionary), 'invalid CIGAR dictionary')
        # Parse each dictionary entry once; M intervals use SAM read coordinates.
        cigar_spans, cigar_matches = [], []
        for cigar in dictionary:
            span = read_pos = 0
            matches = []
            for length, op in re.findall(r'([0-9]+)([MIDNS])', cigar):
                length = int(length)
                if op in 'MDN':
                    span += length
                if op == 'M':
                    matches.append((read_pos, read_pos + length))
                if op in 'SMI':
                    read_pos += length
            cigar_spans.append(span)
            cigar_matches.append(matches)
        ncb, nu, ng, nr, na, nm = block['counts']
        multi = len(self.runs) > 1
        sizes = {0: ncb, 1: ncb, 2: nu, 3: nu if multi else 0, 4: ng if multi else 0,
                 5: ng, 6: nr, 7: na, 8: na, 11: na, 13: na, 14: nm, 15: nm}
        for i, size in sizes.items():
            require(len(c[i]) == size, COLUMNS[i] + ' count mismatch')
        for i, total in ((1, nu), (5, nr), (6, na), (13, nm)):
            require(int(c[i].sum(dtype=np.uint64)) == total, COLUMNS[i] + ' total mismatch')
        for i in (1, 5, 6):
            require(np.all(c[i] > 0), COLUMNS[i] + ' contains zero count')
        if multi:
            require(np.all(c[3] > 0) and int(c[3].sum(dtype=np.uint64)) == ng, 'run group total mismatch')
        else:
            require(ng == nu, 'single-run group count mismatch')
        require(np.all(c[7] < len(self.refs)), 'reference index out of bounds')
        require(np.all(c[8] <= 1), 'invalid strand')
        require(np.all(c[11] < len(dictionary)), 'CIGAR id out of bounds')
        require(np.all((c[15] >= 1) & (c[15] <= 8)), 'invalid mismatch substitution')
        require(len(c[9]) + len(c[10]) == na, 'start column count mismatch')
        maximum = self.header.get('solo', {}).get('outFilterMultimapNmax')
        if maximum is not None:
            require(np.all(c[6] <= maximum), 'too many alignments per read')
        # Reconstruct all mismatch positions in numpy, resetting at each alignment.
        mm_ends = np.cumsum(c[13], dtype=np.uint64)
        mm_starts = mm_ends - c[13]
        mm_positions = np.cumsum(c[14] + np.uint64(1), dtype=np.uint64)
        baselines = np.zeros(na, dtype=np.uint64)
        active = mm_starts > 0
        baselines[active] = mm_positions[mm_starts[active].astype(np.intp) - 1]
        mm_positions -= np.repeat(baselines, c[13].astype(np.intp))
        if nm:
            require(np.all((mm_positions > 0) & (mm_positions <= 1 << 32)), 'mismatch position overflow')
            mm_positions -= np.uint64(1)
        # Local arrays and integer cursors keep the per-read loop free of next() calls.
        cb_delta, cb_nu, umi_delta, umi_ng, run_delta, group_nr, read_na = c[:7]
        refs, strands, absolute, delta, cigar_ids = c[7:12]
        mm_counts, substitutions = c[13], c[15]
        ui = gi = ri = ai = abs_i = delta_i = mi = 0
        cb = 0
        ref_labels = [r[0] for r in self.refs] if names else list(map(str, range(len(self.refs))))
        run_labels = [str(r.get('id') if names and r.get('id') is not None else i)
                      for i, r in enumerate(self.runs)]
        whitelist_size = self.header.get('whitelist', {}).get('size')
        for bi in range(ncb):
            step = int(cb_delta[bi])
            require(bi == 0 or step > 0, 'non-increasing barcodes')
            cb += step
            require(cb <= U32_MAX and (whitelist_size is None or cb < whitelist_size), 'barcode out of bounds')
            if barcodes is not None:
                require(cb < len(barcodes), 'barcode outside supplied whitelist')
            if bi == 0:
                require(cb == block['first'], 'first barcode mismatch')
            cb_label = barcodes[cb] if barcodes is not None else str(cb)
            umi = 0
            for u in range(int(cb_nu[bi])):
                step = int(umi_delta[ui])
                require(u == 0 or step > 0, 'non-increasing UMIs')
                umi += step
                require(umi < 1 << (2 * self.umi_len), 'UMI out of bounds')
                groups = int(umi_ng[ui]) if multi else 1
                ui += 1
                run = 0
                prev_refs, prev_starts = [], []
                umi_label = sequence(umi, self.umi_len) if emit else ''
                for g in range(groups):
                    if multi:
                        run += int(run_delta[gi]) + (1 if g else 0)
                    require(run < len(self.runs), 'run index out of bounds')
                    nreads = int(group_nr[gi])
                    gi += 1
                    for _ in range(nreads):
                        nalign = int(read_na[ri])
                        ri += 1
                        cur_refs, cur_starts, printed = [], [], []
                        for k in range(nalign):
                            ref = int(refs[ai])
                            anchor = None
                            if k < len(prev_refs) and prev_refs[k] == ref:
                                anchor = prev_starts[k]
                            elif k and cur_refs[-1] == ref:
                                anchor = cur_starts[-1]
                            if anchor is None:
                                if abs_i >= len(absolute):
                                    raise ValueError('startAbs exhausted')
                                start = int(absolute[abs_i])
                                abs_i += 1
                            else:
                                if delta_i >= len(delta):
                                    raise ValueError('startDelta exhausted')
                                v = int(delta[delta_i])
                                delta_i += 1
                                start = anchor + ((v >> 1) ^ -(v & 1))
                            if not 0 <= start <= U32_MAX:
                                raise ValueError('start out of bounds')
                            cur_refs.append(ref)
                            cur_starts.append(start)
                            nmm = int(mm_counts[ai])
                            cigar_id = int(cigar_ids[ai])
                            require(start + cigar_spans[cigar_id] <= self.refs[ref][1],
                                    'alignment reference span exceeds reference length')
                            intervals = cigar_matches[cigar_id]
                            interval = 0
                            for m in range(mi, mi + nmm):
                                position = int(mm_positions[m])
                                while interval < len(intervals) and position >= intervals[interval][1]:
                                    interval += 1
                                require(interval < len(intervals) and intervals[interval][0] <= position,
                                        'mismatch position is not inside a CIGAR M operation')
                            if emit:
                                mm = ';'.join(f'{int(mm_positions[m])}:{int(substitutions[m])}'
                                              for m in range(mi, mi + nmm)) if nmm else '-'
                                printed.append(f'{ref_labels[ref]},{start},{int(strands[ai])},{dictionary[int(cigar_ids[ai])]},{mm}')
                            mi += nmm
                            ai += 1
                        prev_refs, prev_starts = cur_refs, cur_starts
                        if emit:
                            yield f'{cb_label}\t{umi_label}\t{run_labels[run]}\t{nalign}\t' + '|'.join(printed)
        require(cb == block['last'], 'last barcode mismatch')
        require((ui, gi, ri, ai, mi) == (nu, ng, nr, na, nm), 'block counts/cursors mismatch')
        require(abs_i == len(absolute) and delta_i == len(delta), 'unconsumed start column values')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('header', 'stats', 'blocks', 'reads', 'check'))
    parser.add_argument('file')
    parser.add_argument('--whitelist', metavar='FILE')
    parser.add_argument('--names', action='store_true')
    args = parser.parse_args()
    try:
        with open(args.file, 'rb') as stream:
            reader = Reader(stream)
            barcodes = whitelist(args.whitelist, reader.header)
            if args.command == 'header':
                print(json.dumps(reader.header, indent=2, ensure_ascii=False))
                return 0
            totals = [0] * 6
            sizes = [[0, 0] for _ in COLUMNS]
            for block in reader.blocks():
                totals = [a + b for a, b in zip(totals, block['counts'])]
                for cid, _, compressed, raw in block['entries']:
                    sizes[cid][0] += compressed
                    sizes[cid][1] += raw
                if args.command == 'blocks':
                    print(block['number'], block['first'], block['last'], block['counts'][3], block['sha256'], sep='\t')
                elif args.command in ('reads', 'check', 'stats'):
                    for line in reader.decode(block, args.command == 'reads', barcodes, args.names):
                        print(line)
            if args.command == 'check':
                print(f'OK {len(reader.index)} {totals[3]}')
            elif args.command == 'stats':
                print('column\tname\tcompressed\traw')
                for i, (name, (compressed, raw)) in enumerate(zip(COLUMNS, sizes)):
                    print(i, name, compressed, raw, sep='\t')
                input_reads = reader.header.get('totals', {}).get('readsInput', 0)
                print('field\tcompressed\traw\tbytes_per_input_read')
                for field, ids in FIELDS.items():
                    compressed = sum(sizes[i][0] for i in ids)
                    raw = sum(sizes[i][1] for i in ids)
                    print(field, compressed, raw, f'{compressed / input_reads:.6f}' if input_reads > 0 else 'NA', sep='\t')
                for label, total in zip(('barcodes', 'UMIs', 'run_groups', 'reads', 'alignments', 'mismatches'), totals):
                    print(label, total, sep='\t')
                print('blocks', len(reader.index), sep='\t')
                print('file_bytes', reader.size, sep='\t')
                print('column_compressed_bytes', sum(s[0] for s in sizes), sep='\t')
                print('column_raw_bytes', sum(s[1] for s in sizes), sep='\t')
                if input_reads > 0:
                    print('bytes_per_input_read', f'{reader.size / input_reads:.6f}', sep='\t')
        return 0
    except (OSError, ValueError, KeyError, IndexError, TypeError, OverflowError, struct.error, zstd.ZstdError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
