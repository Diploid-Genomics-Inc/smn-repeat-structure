"""Pipeline step 23c: every alignment column where the majority state (a gap counts as a state) of SMN1 sub-lineage B1
differs from that of B2 (step 05's sublineage column in marker_lineage.tsv), over the whole copy alignment (gene body
and its 2-kb flanks). For each column: GRCh38 position (in the GRCh38 SMN1 copy; a column that is a gap in that copy is
given the position of the base before it, ref_gap=True), the feature of NM_000344.4 it falls in, the majority state and
its frequency in B1, B2, A and SMN2, SNV or indel, and two artefact checks:
  hp       the longest homopolymer touching the site (the site's base and the base on each side, ungapped) in the B1
           or B2 majority sequence; hp >= 4 is flagged;
  shift    for an event (adjacent differing columns of one kind, merged), the B1 and B2 majority sequences over the
           event +-30 columns, gaps removed: equal means the two differ only in where the aligner put the gap.
The two B copies in neither sub-lineage (sublineage 'B-') are typed at every clean column (both sub-lineages >= 90%).
Each great ape is read from its raw primary-assembly sequence (data/outgroup/regions/, as step 13c): the B1 and the B2
majority sequence over the event +-50 bases are each aligned locally to the ape's 400 kb around its SMN copy, both
strands; the ape is called closer to whichever scores higher (identity >= 0.85 over >= 60 columns, else '?'), and for
a clean SNV its base at the site is read from the B1-context alignment when no gap lies within 3 columns.
The sub-lineages were cut from a tree built on this alignment, so how cleanly a column separates them is partly built in.
Reads results/sv/copies_with_outgroups.aln.fa (same columns as copies.aln.fa), copy_tips.tsv, marker_lineage.tsv,
data/refs_seq/smn1_smn2_refseq.gb, data/outgroup/regions/*.fa.
Writes results/sv/b1b2_sites.tsv, b1b2_events.tsv, b1b2_summary.json."""
import sys, glob, re, json, collections, numpy as np, pandas as pd
sys.path.insert(0, 'scripts'); from smnlib import read_genbank
O = 'results/sv'; OFF = 70923086; CLEAN = 0.9; HP = 4; SH = 30; F = 50
MIN_ID, MIN_LEN, GAPWIN = 0.85, 60, 3
names, seqs = [], []
for l in open(f'{O}/copies_with_outgroups.aln.fa'):
    l = l.strip()
    if l.startswith('>'): names.append(l[1:].split()[0]); seqs.append([])
    else: seqs[-1].append(l.upper())
M = np.array([np.frombuffer(''.join(s).encode(), dtype=np.uint8) for s in seqs]); del seqs
idx = {n: i for i, n in enumerate(names)}; NC = M.shape[1]
t = pd.read_csv(f'{O}/copy_tips.tsv', sep='\t'); ml = pd.read_csv(f'{O}/marker_lineage.tsv', sep='\t')
G = collections.defaultdict(list)
for r in ml.itertuples():
    if r.tip not in idx: continue
    if r[3] == 'SMN1': G[r.sublineage].append(idx[r.tip])
    elif r[3] == 'SMN2': G['SMN2'].append(idx[r.tip])
n = {k: len(v) for k, v in G.items()}
exp = ml[ml['class'] == 'SMN1'].sublineage.value_counts().to_dict()
assert all(n[k] == exp[k] for k in ['A', 'B1', 'B2', 'B-']), (n, exp)
assert n['SMN2'] == int((ml['class'] == 'SMN2').sum())
ref = idx[t[(t.copy_class == 'SMN1') & t.src.str.startswith('GCA_000001405')].tip.iloc[0]]
rseq = bytes(M[ref][M[ref] != ord('-')]).decode()
rpos = np.cumsum(M[ref] != ord('-')) - 1
# NM_000344.4 exons and CDS located in the GRCh38 copy (as step 23; c.840 checks the frame)
g = read_genbank('data/refs_seq/smn1_smn2_refseq.gb')['NM_000344.4']
EXN = ['1', '2a', '2b', '3', '4', '5', '6', '7', '8']; EX = []
for name, (a, b) in zip(EXN, g['exons']):
    p = rseq.find(g['seq'][a - 1:b]); assert p >= 0, name
    EX.append((name, OFF + p + 1, OFF + p + (b - a + 1), a, b))
def m2g(m):   # mRNA coordinate -> GRCh38
    for name, ga, gb, a, b in EX:
        if a <= m <= b: return ga + (m - a)
cds_g = (m2g(g['cds'][0]), m2g(g['cds'][1]))
assert m2g(g['cds'][0] + 840 - 1) == 70951946
def feature(p):
    for name, ga, gb, a, b in EX:
        if ga <= p <= gb:
            if p < cds_g[0]: return f"5'UTR (exon {name})"
            if p > cds_g[1]: return f"3'UTR (exon {name})"
            return f'coding (exon {name})'
    for i in range(len(EX) - 1):
        if EX[i][2] < p < EX[i + 1][1]: return 'intron ' + EX[i][0]
    return 'upstream flank' if p < EX[0][1] else 'downstream flank'
def state(rows, c):
    cnt = collections.Counter(M[rows, c].tobytes().decode()); s, k = cnt.most_common(1)[0]; return s, k / len(rows)
# majority sequences of B1 and B2 over every column
cons = {}
for k in ['B1', 'B2']:
    sub = M[G[k]]; out = []
    for c in range(NC):
        v, cn = np.unique(sub[:, c], return_counts=True); out.append(chr(v[cn.argmax()]))
    cons[k] = ''.join(out)
def hp_len(s, c):
    """longest run of one base among the runs holding the site's base and the nearest base on each side (gaps removed)."""
    left = c - 1
    while left >= 0 and s[left] == '-': left -= 1
    right = c + 1
    while right < len(s) and s[right] == '-': right += 1
    u = s.replace('-', ''); m = np.cumsum([ch != '-' for ch in s]) - 1   # ungapped index of each column
    pts = [m[left]] if left >= 0 else []
    if s[c] != '-': pts.append(m[c])
    if right < len(s): pts.append(m[right])
    best = 0
    for q in pts:
        b = u[q]; i = q; j = q
        while i > 0 and u[i - 1] == b: i -= 1
        while j < len(u) - 1 and u[j + 1] == b: j += 1
        best = max(best, j - i + 1)
    return best
rows = []
for c in range(NC):
    s1, f1 = state(G['B1'], c); s2, f2 = state(G['B2'], c)
    if s1 == s2: continue
    a, fa = state(G['A'], c); s, fs = state(G['SMN2'], c)
    nb = [chr(M[i, c]) for i in G['B-']]
    rows.append(dict(col=c, grch38=int(OFF + rpos[c] + 1), ref_gap=bool(M[ref, c] == ord('-')), B1=s1, fB1=round(f1, 3), B2=s2, fB2=round(f2, 3),
                     A=a, fA=round(fa, 3), SMN2=s, fSMN2=round(fs, 3), Bminus=''.join(nb),
                     kind='indel' if '-' in (s1, s2) else 'SNV', hp=max(hp_len(cons['B1'], c), hp_len(cons['B2'], c))))
S = pd.DataFrame(rows)
S['clean'] = np.minimum(S.fB1, S.fB2) >= CLEAN
S['feature'] = S.grch38.map(feature)
S['hp_flag'] = S.hp >= HP
S['A_shares'] = np.where(S.A == S.B1, 'B1', np.where(S.A == S.B2, 'B2', 'neither'))
S['SMN2_shares'] = np.where(S.SMN2 == S.B1, 'B1', np.where(S.SMN2 == S.B2, 'B2', 'neither'))
S['event'] = ((S.col.diff() != 1) | (S.kind != S.kind.shift())).cumsum()
# placement check per event
def shift_only(c0, c1):
    lo, hi = max(0, c0 - SH), min(NC, c1 + SH + 1)
    return cons['B1'][lo:hi].replace('-', '') == cons['B2'][lo:hi].replace('-', '')
# ape reads (as step 13c)
RC = str.maketrans('ACGTN', 'TGCAN')
def rd(f): return ''.join(l.strip() for l in open(f) if not l.startswith('>')).upper()
regs = {f.split('/')[-1].split('_')[0]: rd(f)[2350000:2750000] for f in sorted(glob.glob('data/outgroup/regions/*.fa'))}
APES = ['chimp', 'bonobo', 'gorilla', 'orangutan']; assert set(regs) == set(APES)
RCREG = {k: v.translate(RC)[::-1] for k, v in regs.items()}
def sw(a, b):
    n_, m_ = len(a), len(b); H = [[0] * (m_ + 1) for _ in range(n_ + 1)]; T = [[0] * (m_ + 1) for _ in range(n_ + 1)]; best = (0, 0, 0)
    for i in range(1, n_ + 1):
        Hi, Hp, Ti, ai = H[i], H[i - 1], T[i], a[i - 1]
        for j in range(1, m_ + 1):
            d = Hp[j - 1] + (2 if ai == b[j - 1] else -3); u = Hp[j] - 5; l = Hi[j - 1] - 5
            v = max(0, d, u, l); Hi[j] = v; Ti[j] = (0 if v == 0 else 1 if v == d else 2 if v == u else 3)
            if v > best[0]: best = (v, i, j)
    _, i, j = best; A_, B_ = [], []
    while i > 0 and j > 0 and T[i][j]:
        tt = T[i][j]
        if tt == 1: A_.append(a[i - 1]); B_.append(b[j - 1]); i -= 1; j -= 1
        elif tt == 2: A_.append(a[i - 1]); B_.append('-'); i -= 1
        else: A_.append('-'); B_.append(b[j - 1]); j -= 1
    return best[0], ''.join(A_[::-1]), ''.join(B_[::-1]), i
def best_hit(q, ape):
    hits = []
    for ss in (regs[ape], RCREG[ape]):
        seeds = set()
        for k in range(0, len(q) - 14, 3):
            for m in re.finditer(q[k:k + 14], ss): seeds.add(m.start() - k)
        reps = []
        for c in sorted(seeds):
            if not reps or c - reps[-1] > 40: reps.append(c)
        for c in reps[:30]:
            lo = max(0, c - 40); hits.append(sw(q, ss[lo:c + len(q) + 40]))
    hits.sort(key=lambda h: -h[0]); return hits[0] if hits else None
def context(k, c0, c1):
    """ungapped majority sequence of k over the event and F bases each side; returns seq and the index of the event's first base."""
    s = cons[k]; L_ = []; i = c0 - 1
    while i >= 0 and len(L_) < F:
        if s[i] != '-': L_.append(s[i])
        i -= 1
    R_ = []; i = c1 + 1
    while i < NC and len(R_) < F:
        if s[i] != '-': R_.append(s[i])
        i += 1
    mid = s[c0:c1 + 1].replace('-', '')
    return ''.join(L_[::-1]) + mid + ''.join(R_), len(L_)
ev = []
for e, d in S.groupby('event'):
    c0, c1 = int(d.col.min()), int(d.col.max())
    r = dict(event=int(e), col0=c0, col1=c1, ncols=c1 - c0 + 1, grch38=int(d.grch38.min()), kind=d.kind.iloc[0], feature=d.feature.iloc[0],
             clean=bool(d.clean.all()), sep=float(np.minimum(d.fB1, d.fB2).min()), hp=int(d.hp.max()), hp_flag=bool(d.hp_flag.any()),
             shift_only=shift_only(c0, c1), B1=cons['B1'][c0:c1 + 1], B2=cons['B2'][c0:c1 + 1],
             A_shares=d.A_shares.iloc[0] if d.A_shares.nunique() == 1 else 'mixed', SMN2_shares=d.SMN2_shares.iloc[0] if d.SMN2_shares.nunique() == 1 else 'mixed')
    # the unassigned B copies: which sub-lineage they match over the event's columns
    for j, ti in enumerate(G['B-']):
        got = M[ti, c0:c1 + 1].tobytes().decode()
        r[f'Bminus{j + 1}'] = 'B1' if got == r['B1'] else 'B2' if got == r['B2'] else 'other:' + got
    ev.append(r)
E = pd.DataFrame(ev)
for ape in APES: E[ape] = ''; E[ape + '_base'] = ''
for i, r in E[E.clean].iterrows():
    q1, o1 = context('B1', r.col0, r.col1); q2, _ = context('B2', r.col0, r.col1)
    for ape in APES:
        h1, h2 = best_hit(q1, ape), best_hit(q2, ape)
        ok = lambda h: h is not None and len(h[1]) >= MIN_LEN and sum(x == y for x, y in zip(h[1], h[2])) / len(h[1]) >= MIN_ID
        if not (ok(h1) or ok(h2)): call = '?'
        elif h1 is None or (h2 is not None and h2[0] > h1[0]): call = 'B2'
        elif h2 is None or h1[0] > h2[0]: call = 'B1'
        else: call = 'tie'
        E.at[i, ape] = call
        if r.kind == 'SNV' and r.ncols == 1 and ok(h1):
            _, A_, B_, i0 = h1; qi, col = i0, None
            for k, ch in enumerate(A_):
                if ch != '-':
                    if qi == o1: col = k; break
                    qi += 1
            if col is not None and '-' not in A_[max(0, col - GAPWIN):col + GAPWIN + 1] + B_[max(0, col - GAPWIN):col + GAPWIN + 1]:
                E.at[i, ape + '_base'] = B_[col]
            else: E.at[i, ape + '_base'] = '?'
S.to_csv(f'{O}/b1b2_sites.tsv', sep='\t', index=False); E.to_csv(f'{O}/b1b2_events.tsv', sep='\t', index=False)
C = E[E.clean]
apes_closer = {ape: C[ape].value_counts().to_dict() for ape in APES}
summ = dict(n=n, columns=len(S), columns_clean=int(S.clean.sum()), columns_clean_snv=int((S.clean & (S.kind == 'SNV')).sum()),
            columns_clean_indel=int((S.clean & (S.kind == 'indel')).sum()), events=len(E), events_clean=len(C),
            events_clean_by_kind=C.kind.value_counts().to_dict(),
            clean_hp_flag=int(C.hp_flag.sum()), clean_shift_only=int(C.shift_only.sum()),
            clean_robust=int((~C.hp_flag & ~C.shift_only).sum()), clean_robust_by_kind=C[~C.hp_flag & ~C.shift_only].kind.value_counts().to_dict(),
            clean_by_feature=C.feature.value_counts().to_dict(), clean_A_shares=C.A_shares.value_counts().to_dict(),
            clean_SMN2_shares=C.SMN2_shares.value_counts().to_dict(),
            Bminus={f'Bminus{j + 1}': C[f'Bminus{j + 1}'].map(lambda x: x if x in ('B1', 'B2') else 'other').value_counts().to_dict() for j in range(len(G['B-']))},
            Bminus_tips=[names[i] for i in G['B-']], apes_closer=apes_closer)
# polarity: at a clean event where A carries B1's or B2's state, that state is the older one (shared with A); does each
# unassigned B copy, and each ape, carry it?
P = C[C.A_shares.isin(['B1', 'B2'])]
summ['clean_polarised'] = len(P)
for j in range(len(G['B-'])):
    k = f'Bminus{j + 1}'; x = P[k]
    summ[k + '_vs_A'] = dict(older=int((x == P.A_shares).sum()), derived=int(x.isin(['B1', 'B2']).sum() - (x == P.A_shares).sum()), other=int((~x.isin(['B1', 'B2'])).sum()))
summ['apes_vs_A'] = {ape: dict(older=int((P[ape] == P.A_shares).sum()), derived=int((P[ape].isin(['B1', 'B2']) & (P[ape] != P.A_shares)).sum()),
                               tie_or_unread=int((~P[ape].isin(['B1', 'B2'])).sum())) for ape in APES}
R = P[~P.hp_flag]
summ['robust_polarised'] = len(R)
for j in range(len(G['B-'])):
    k = f'Bminus{j + 1}'; x = R[k]
    summ[k + '_vs_A_robust'] = dict(older=int((x == R.A_shares).sum()), derived=int(x.isin(['B1', 'B2']).sum() - (x == R.A_shares).sum()), other=int((~x.isin(['B1', 'B2'])).sum()))
summ['derived_on_robust'] = dict(on_B1=int((R.A_shares == 'B2').sum()), on_B2=int((R.A_shares == 'B1').sum()))
json.dump(summ, open(f'{O}/b1b2_summary.json', 'w'), indent=1)
print(json.dumps(summ, indent=1))
