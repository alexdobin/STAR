#!/usr/bin/env python3
"""Canonical saved-alignment reads from samtools view -h (Python >= 3.8).

Coordinate-sorted records are grouped by QNAME in a dictionary. Completed NH
sets are emitted immediately; only unfinished multimappers retain alignment
data. Completed names retain a sentinel to detect excess records/NH errors,
keeping memory practical for ~20M reads without retaining their SAM records. Input must contain all alignments of each read.
"""
import argparse
import collections
import json
import re
import sys

CIGAR = re.compile(r'(\d+)([MIDNSHP=X])')
MD = re.compile(r'\d+|\^[A-Za-z]+|[A-Za-z]')
BASE = {base: i for i, base in enumerate('ACGT')}
OPS = {op: i for i, op in enumerate('MIDNSHP=X')}
COVERAGE = ('reads', 'alignments', 'reverse_strand_alignments',
            'soft_clipped_alignments', 'alignments_with_I', 'alignments_with_D',
            'alignments_with_N', 'multimapping_reads', 'mismatches_code_1_3',
            'mismatches_code_4_7', 'mismatches_code_8', 'reads_without_UB_with_CB')


def alignment(fields, tags, references, coverage):
    flag, start = int(fields[1]), int(fields[3]) - 1
    cigar, seq = fields[5], fields[9].upper()
    ops = [(int(n), op) for n, op in CIGAR.findall(cigar)]
    if not ops or ''.join(f'{n}{op}' for n, op in ops) != cigar:
        raise ValueError('invalid CIGAR: ' + cigar)
    # MD counts M and D, excluding N, I and clipping. Map its coordinates
    # back to SEQ offsets; deleted reference positions have no read offset.
    positions = []
    read_pos = 0
    for n, op in ops:
        if n <= 0:
            raise ValueError('zero-length CIGAR operation')
        if op in 'M=X':
            positions.extend(range(read_pos, read_pos + n))
            read_pos += n
        elif op == 'D':
            positions.extend([None] * n)
        elif op in 'IS':
            read_pos += n
        elif op not in 'NHP':
            raise ValueError('unsupported CIGAR operation: ' + op)
    if read_pos != len(seq):
        raise ValueError('CIGAR/SEQ lengths differ')
    md = tags['MD']
    tokens = MD.findall(md)
    if ''.join(tokens) != md:
        raise ValueError('invalid MD: ' + md)
    mm, offset = [], 0
    for token in tokens:
        if token[0].isdigit():
            end = offset + int(token)
            if end > len(positions) or any(p is None for p in positions[offset:end]):
                raise ValueError('MD matches overlap deletion or exceed CIGAR')
            # A read N is a mismatch even if an unusual MD encodes it as a match.
            for p in positions[offset:end]:
                if seq[p] not in BASE:
                    mm.append((p, 8))
            offset = end
        elif token[0] == '^':
            end = offset + len(token) - 1
            if end > len(positions) or any(p is not None for p in positions[offset:end]):
                raise ValueError('MD deletion disagrees with CIGAR')
            offset = end
        else:
            if offset >= len(positions) or positions[offset] is None:
                raise ValueError('MD mismatch outside an aligned base')
            p = positions[offset]
            r, g = BASE.get(seq[p], 4), BASE.get(token.upper(), 4)
            code = (r - g) & 3 if r < 4 and g < 4 else 4 + r
            if code == 0:
                raise ValueError('MD mismatch names the matching read base')
            mm.append((p, code))
            offset += 1
    if offset != len(positions):
        raise ValueError('MD does not consume CIGAR')
    strand = int(bool(flag & 16))
    coverage['alignments'] += 1
    coverage['reverse_strand_alignments'] += strand
    present = {op for _, op in ops}
    coverage['soft_clipped_alignments'] += int('S' in present)
    for op in 'IDN':
        coverage['alignments_with_' + op] += int(op in present)
    for _, code in mm:
        coverage['mismatches_code_' + ('1_3' if code <= 3 else '4_7' if code <= 7 else '8')] += 1
    key = (references[fields[2]], start, strand,
           tuple((n << 4) | OPS[op] for n, op in ops), tuple(mm))
    mismatch_text = ';'.join(f'{p}:{code}' for p, code in mm) or '-'
    text = f'{fields[2]},{start},{strand},{cigar},{mismatch_text}'
    return key, text


def convert(stream, output, coverage):
    references, pending = {}, {}
    for line in stream:
        if line.startswith('@'):
            if line.startswith('@SQ\t'):
                values = dict(field.split(':', 1) for field in line.rstrip('\n').split('\t')[1:])
                references[values['SN']] = len(references)
            continue
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 11:
            raise ValueError('incomplete SAM record')
        if int(fields[1]) & 4:
            continue
        tags = {field[:2]: field[5:] for field in fields[11:]}
        if tags.get('CB', '-') == '-':
            continue
        name = (tags.get('RG'), fields[0])
        identity = (tags['CB'], tags['UR'], tags.get('RG', '0'))
        nh = int(tags['NH'])
        if nh < 1:
            raise ValueError('NH must be positive')
        if name in pending and pending[name] is None:
            raise ValueError("more records than NH for " + repr(name))
        entry = pending.get(name)
        if entry is None:
            entry = [identity, nh, False, []]
            pending[name] = entry
        elif entry[0] != identity or entry[1] != nh:
            raise ValueError('inconsistent barcode, UMI, run or NH for ' + repr(name))
        entry[2] |= tags.get('UB', '-') == '-'
        entry[3].append(alignment(fields, tags, references, coverage))
        if len(entry[3]) == nh:
            entry[3].sort(key=lambda a: a[0])
            output.write('\t'.join(identity) + f'\t{nh}\t' + '|'.join(a[1] for a in entry[3]) + '\n')
            coverage['reads'] += 1
            coverage['multimapping_reads'] += int(nh > 1)
            coverage['reads_without_UB_with_CB'] += int(entry[2])
            pending[name] = None
    for name, entry in pending.items():
        if entry is not None:
            raise ValueError(f'incomplete read {name}: {len(entry[3])} records, NH={entry[1]}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--coverage', metavar='FILE', help='write coverage counts as JSON')
    args = parser.parse_args()
    coverage = collections.Counter({key: 0 for key in COVERAGE})
    try:
        convert(sys.stdin, sys.stdout, coverage)
        if args.coverage:
            with open(args.coverage, 'w') as out:
                json.dump(dict(coverage), out, indent=2, sort_keys=True)
                out.write('\n')
    except (ValueError, KeyError, IndexError, OSError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
