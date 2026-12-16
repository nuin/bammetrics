"""Python model of Picard 3.5.0 ClusterCrosscheckMetrics (spec-Cluster sections 2 to 4):
the filter LOD_SCORE > threshold, the union-find ids, the three HashMap orders and the row
HashSet by MetricBase.hashCode. Held to Picard on 27 synthetic graphs (cluster rows equal in
all); crosscheck_inputs.cluster_cases writes those graphs."""
from decimal import Decimal, ROUND_HALF_DOWN
import math

FIELDS = ["LEFT_GROUP_VALUE","RIGHT_GROUP_VALUE","RESULT","DATA_TYPE","LOD_SCORE","LOD_SCORE_TUMOR_NORMAL","LOD_SCORE_NORMAL_TUMOR",
 "LEFT_RUN_BARCODE","LEFT_LANE","LEFT_MOLECULAR_BARCODE_SEQUENCE","LEFT_LIBRARY","LEFT_SAMPLE","LEFT_FILE",
 "RIGHT_RUN_BARCODE","RIGHT_LANE","RIGHT_MOLECULAR_BARCODE_SEQUENCE","RIGHT_LIBRARY","RIGHT_SAMPLE","RIGHT_FILE"]
DOUBLES = {"LOD_SCORE","LOD_SCORE_TUMOR_NORMAL","LOD_SCORE_NORMAL_TUMOR"}
INTS = {"LEFT_LANE","RIGHT_LANE"}
OUT = ["CLUSTER","CLUSTER_SIZE"] + FIELDS

def jhash(s):
    h = 0
    b = s.encode("utf-16-be")
    for i in range(0, len(b), 2):
        h = (31*h + (b[i]<<8 | b[i+1])) & 0xffffffff
    return h - (1<<32) if h >= 1<<31 else h

def parse_double(t):
    if t in ("?", "-?"): return math.nan
    return float(t)

def fmt_double(v):
    if math.isnan(v): return "?"
    if math.isinf(v): return "?" if v > 0 else "-?"
    d = Decimal(v).quantize(Decimal("0.000001"), rounding=ROUND_HALF_DOWN)
    s = format(d, "f")
    if "." in s: s = s.rstrip("0").rstrip(".")
    if s == "-0": s = "-0"
    return s

def fmt(name, v):
    if v is None: return ""
    if name in DOUBLES: return fmt_double(v)
    return str(v)

def spread(h):
    h &= 0xffffffff
    return h ^ (h >> 16)

class JMap:
    """java.util.HashMap: bins as lists, putVal tail insert, computeIfAbsent head insert."""
    def __init__(self):
        self.cap = 16; self.bins = [[] for _ in range(16)]; self.size = 0
    def _grow(self):
        nc = self.cap*2; nb = [[] for _ in range(nc)]
        for b in self.bins:
            for e in b: nb[spread(e[0]) & (nc-1)].append(e)
        self.cap, self.bins = nc, nb
    def put(self, h, key, eq):  # putIfAbsent / add, tail insert
        b = self.bins[spread(h) & (self.cap-1)]
        for e in b:
            if e[0] == h and eq(e[1], key): return False
        b.append((h, key)); n = len(b)
        if n >= 9:  # binCount >= TREEIFY_THRESHOLD - 1 after append
            if self.cap >= 64: raise RuntimeError("tree bin")
            self._grow()
        self.size += 1
        if self.size > self.cap*3//4: self._grow()
        return True
    def compute_if_absent(self, h, key, eq):
        if self.size > self.cap*3//4: self._grow()
        b = self.bins[spread(h) & (self.cap-1)]
        for e in b:
            if e[0] == h and eq(e[1], key): return False
        before = len(b)
        b.insert(0, (h, key))
        self.size += 1
        if before >= 7:
            if self.cap >= 64: raise RuntimeError("tree bin")
            self._grow()
        return True
    def keys(self):
        return [e[1] for b in self.bins for e in b]

def read_rows(path):
    lines = open(path, encoding="utf-8").read().split("\n")
    i = 0
    while i < len(lines) and not lines[i].startswith("## METRICS CLASS"): i += 1
    if i >= len(lines): return []
    cols = lines[i+1].split("\t"); rows = []
    for line in lines[i+2:]:
        if line.strip() == "": break
        cells = line.split("\t")
        r = {}
        for c, t in zip(cols, cells):
            if c not in FIELDS: continue
            if t == "": r[c] = None
            elif c in DOUBLES: r[c] = parse_double(t)
            elif c in INTS: r[c] = int(t)
            else: r[c] = t
        rows.append(r)
    return rows

def find(g, i):
    while g[i] != i: i = g[i]
    return i

def cluster(rows, threshold):
    nodes = []; index = {}; nbrs = []
    def add(n):
        if n not in index:
            index[n] = len(nodes); nodes.append(n); nbrs.append([])
        return index[n]
    for r in rows:
        if r["LOD_SCORE"] > threshold:  # NaN false
            a = add(r["LEFT_GROUP_VALUE"]); b = add(r["RIGHT_GROUP_VALUE"])
            if b not in nbrs[a]: nbrs[a].append(b)
            if a not in nbrs[b]: nbrs[b].append(a)
    g = list(range(len(nodes)))
    for i in range(len(nodes)):
        for j in nbrs[i]:
            r1, r2 = find(g, j), find(g, i)
            if r1 != r2: g[r1] = r2
    rep = {n: find(g, index[n]) for n in nodes}
    # clusters: HashMap<String,Integer> by toMap (putIfAbsent) in nodes order
    m1 = JMap()
    for n in nodes: m1.put(jhash(n) if n is not None else 0, n, lambda a, b: a == b)
    # groupingBy over m1 iteration: computeIfAbsent of Integer ids
    m2 = JMap(); members = {}
    for n in m1.keys():
        cid = rep[n]; m2.compute_if_absent(cid, cid, lambda a, b: a == b)
        members.setdefault(cid, set()).add(n)
    m3 = JMap()
    for cid in m2.keys(): m3.put(cid, cid, lambda a, b: a == b)
    out = []
    for cid in m3.keys():
        s = members[cid]
        hs = JMap()
        for r in rows:
            if r.get("LEFT_GROUP_VALUE") in s and r.get("RIGHT_GROUP_VALUE") in s:
                cells = [str(cid), str(len(s))] + [fmt(f, r.get(f)) for f in FIELDS]
                h = 0
                for c in cells: h = (31*h + jhash(c)) & 0xffffffff
                h = h - (1<<32) if h >= 1<<31 else h
                hs.put(h, tuple(cells), lambda a, b: a == b)
        out.extend(hs.keys())
    return out

def picard_rows(path):
    lines = open(path, encoding="utf-8").read().split("\n")
    i = 0
    while i < len(lines) and not lines[i].startswith("## METRICS CLASS"): i += 1
    if i >= len(lines): return []
    assert lines[i+1].split("\t") == OUT, lines[i+1]
    rows = []
    for line in lines[i+2:]:
        if line == "": break
        rows.append(tuple(line.split("\t")))
    return rows
