"""Pipeline step 34d: directed bundle graph of the study's final (coarse) decomposition, results/decomp/smn.bed.
Researcher 2026-11-21: 'create a directed graph (5' -> 3', cen -> tel) using the smn.bed too'.
Every window is in GRCh38 orientation (cen -> tel; step 00a checks orientation '+' for all 440), so window order
is cen -> tel. A node is a bundle id read on one strand (e.g. 1+ and 1-), as the 25 final bundles of smn.bed.
An edge joins two consecutive segments of one window, in window order; its weight counts the windows that walk it
(each window once per edge) and its traversals count every walk. GFA: one S line per bundle id, L lines carry the
strands, one P line per window (its walk). GEXF: oriented nodes, directed edges; date fixed so reruns are identical.
Outputs results/sv/graph/smn_bundle_graph.{gfa,gexf} and smn_bundle_graph.json."""
import json, os, re, collections, networkx as nx
B, O = 'results/decomp/smn.bed', 'results/sv/graph'; os.makedirs(O, exist_ok=True)
win = collections.defaultdict(list); blen = {}
for l in open(B):
    if l.startswith('#'): continue
    c, s, e, nm = l.rstrip('\n').split('\t')[:4]
    b, ln, st = nm.split(':')[:3]
    assert st in '01', nm
    win[c].append((int(s), int(e), int(b), '+' if st == '0' else '-')); blen[int(b)] = int(ln)
assert len(win) == 440, len(win)
nodes = collections.Counter(); bp = collections.Counter(); ew = collections.Counter(); et = collections.Counter(); gap = collections.defaultdict(list)
paths = {}
for c, segs in win.items():
    segs.sort(); seen = set(); paths[c] = [f'{b}{o}' for _, _, b, o in segs]
    for s, e, b, o in segs: nodes[(b, o)] += 1; bp[(b, o)] += e - s
    for (s1, e1, b1, o1), (s2, e2, b2, o2) in zip(segs, segs[1:]):
        k = ((b1, o1), (b2, o2)); et[k] += 1; gap[k].append(s2 - e1)
        if k not in seen: ew[k] += 1; seen.add(k)
nm = lambda n: f'{n[0]}{n[1]}'
with open(f'{O}/smn_bundle_graph.gfa', 'w') as g:
    g.write('H\tVN:Z:1.0\n# directed bundle graph of results/decomp/smn.bed (25 final bundles), windows read cen -> tel; step 34d\n')
    for b in sorted(blen): g.write(f'S\t{b}\t*\tLN:i:{blen[b]}\tSC:i:{nodes[(b,"+")]+nodes[(b,"-")]}\n')
    for k in sorted(ew): g.write(f'L\t{k[0][0]}\t{k[0][1]}\t{k[1][0]}\t{k[1][1]}\t*\tWN:i:{ew[k]}\tTR:i:{et[k]}\n')
    for c in sorted(paths): g.write(f'P\t{c}\t{",".join(paths[c])}\t*\n')
G = nx.DiGraph()
for n in sorted(nodes): G.add_node(nm(n), bundle=n[0], strand=n[1], segments=nodes[n], bases=bp[n])
for k in sorted(ew):
    gs = sorted(gap[k]); G.add_edge(nm(k[0]), nm(k[1]), weight=ew[k], windows=ew[k], traversals=et[k], median_gap_bp=gs[len(gs)//2])
p = f'{O}/smn_bundle_graph.gexf'; nx.write_gexf(G, p)
txt = re.sub(r'lastmodifieddate="[^"]*"', 'lastmodifieddate="2026-11-21"', open(p).read()); open(p, 'w').write(txt)
nseg = sum(len(v) for v in win.values()); assert sum(nodes.values()) == nseg and sum(et.values()) == nseg - len(win)
summ = dict(windows=len(win), segments=nseg, bundle_ids=len(blen), oriented_nodes=G.number_of_nodes(), edges=G.number_of_edges(),
            edges_in_ge_10_windows=sum(1 for v in ew.values() if v >= 10), self_loops=sum(1 for k in ew if k[0] == k[1]))
json.dump(summ, open(f'{O}/smn_bundle_graph.json', 'w'), indent=1); print(json.dumps(summ, indent=1))
