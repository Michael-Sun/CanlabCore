"""Restart markers of an AcqKnowledge .acq file, and the scanner pulses around each, as JSON.

Called by canlab_qc_acq_restarts.m:  python canlab_qc_read_acq.py file.acq out.json trigger_regexp
Reads the header and WINDOW seconds on either side of each restart. The .acq file is opened read-only.
Needs bioread and numpy.
"""
import json
import re
import sys

import numpy as np
import bioread
from bioread.reader import Reader

WINDOW = 45.0


def onsets(x, fs, t0):
    """Times (s) of upward crossings of half the range; none when the channel is flat (range < 1)."""
    if x.size < 2 or np.ptp(x) < 1:
        return np.array([])
    hi = x > (x.max() + x.min()) / 2
    return t0 + (np.flatnonzero(hi[1:] & ~hi[:-1]) + 1) / fs


def lcm(values):
    n = 1
    for v in values:
        a, b = n, v
        while b:
            a, b = b, a % b
        n = n * v // a
    return n


def read_window(fh, start, d, k, t1, t2):
    """Channel k between t1 and t2 s, from uncompressed interleaved samples: (values, rate, time of first value)."""
    div = [c.frequency_divider for c in d.channels]
    cycle = lcm(div)
    pos, nb = [], 0
    for t in range(cycle):
        for i, c in enumerate(d.channels):
            if t % div[i] == 0:
                if i == k:
                    pos.append(nb)
                nb += c.dtype.itemsize
    c = d.channels[k]
    fs = d.samples_per_second
    c0, c1 = int(max(0, t1) * fs) // cycle, int(t2 * fs) // cycle
    fh.seek(start + c0 * nb)
    raw = np.frombuffer(fh.read((c1 - c0) * nb), 'u1')
    n = len(raw) // nb
    raw = raw[:n * nb].reshape(n, nb)
    sz = c.dtype.itemsize
    x = np.stack([raw[:, q:q + sz].copy().view(c.dtype)[:, 0] for q in pos], 1).ravel().astype(float)
    return x * c.raw_scale_factor + c.raw_offset, fs / div[k], c0 * cycle / fs


def main(path, out, expr):
    with open(path, 'rb') as fh:
        rd = Reader(fh)
        rd._read_headers()
        d = rd.datafile
        fs = d.samples_per_second
        marks = [m for m in d.event_markers if m.type_code == 'apnd']
        names = [c.name for c in d.channels]
        hit = [i for i, n in enumerate(names) if re.search(expr, n, re.I)]
        restarts = []
        full = None
        for a, b in zip(marks[:-1], marks[1:]):
            t = b.sample_index / fs
            ta, tb = a.date_created_utc, b.date_created_utc
            lost = None
            if ta and tb:
                lost = (tb - ta).total_seconds() - (b.sample_index - a.sample_index) / fs
            p = np.array([])
            if hit:
                if d.is_compressed:
                    if full is None:
                        full = bioread.read_file(path, channel_indexes=[hit[0]]).channels[hit[0]]
                    r = full.samples_per_second
                    i0 = int(max(0, t - WINDOW) * r)
                    p = onsets(np.asarray(full.data[i0:int((t + WINDOW) * r)]), r, i0 / r)
                else:
                    p = onsets(*read_window(fh, rd.data_start_offset, d, hit[0], t - WINDOW, t + WINDOW))
            restarts.append(dict(time=t, lost=lost, label=b.text, before=p[p < t].tolist(), after=p[p >= t].tolist()))
    with open(out, 'w') as f:
        json.dump(dict(file=path, channel=names[hit[0]] if hit else '', channels=names, n_markers=len(marks), restarts=restarts), f)


if __name__ == '__main__':
    main(*sys.argv[1:4])
