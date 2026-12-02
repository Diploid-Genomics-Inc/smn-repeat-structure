"""Pipeline step 34c: GFA and GEXF of the study's own (coarse) MAP graph.
Researcher 2026-11-21: new GEXF/GFA from the latest bundle decomposition, the MAP graph and its filtered form.
Inputs, written by step 00's `pangea cohort bundle decomp -w 48 -k 55 -r 4 --min-span 16 --min-branch-size 29
--bundle-length-cutoff 4238 --bundle-merge-distance 4238` on all 440 windows (data/derived/decomp/, not in git):
  smn.mapg.gfa   the original MAP graph (every shimmer-pair vertex);
  smn.pmapg.gfa  the principal MAP graph: vertices kept for the principal bundles (BN = bundle id, BP = position).
Outputs results/sv/graph/smn_{mapg,pmapg}.{gfa,gexf} and graph_export.json. GEXF date fixed, so reruns are identical."""
import json, os, re, networkx as nx
D, O = 'data/derived/decomp', 'results/sv/graph'; os.makedirs(O, exist_ok=True)
summ = {}
for name in ['mapg', 'pmapg']:
    src = f'{D}/smn.{name}.gfa'; G = nx.DiGraph(); nS = nL = 0
    with open(src) as f, open(f'{O}/smn_{name}.gfa', 'w') as g:
        for l in f:
            g.write(l)
            if l.startswith('H'):
                g.write(f'# study decomposition, {"original MAP graph" if name=="mapg" else "principal MAP graph (filtered to principal bundles)"}; copied by step 34c from {src}\n')
            t = l.rstrip('\n').split('\t')
            if t[0] == 'S':
                nS += 1; tags = {x.split(':')[0]: x.split(':', 2)[2] for x in t[3:]}
                a = dict(length=int(tags['LN']), shimmers=tags['SN'])
                if 'BN' in tags: a.update(bundle=int(tags['BN']), bundle_pos=int(tags['BP']))
                G.add_node(t[1], **a)
            elif t[0] == 'L':
                nL += 1; sc = [x for x in t[6:] if x.startswith('SC:i:')]
                G.add_edge(t[1], t[3], from_orient=t[2], to_orient=t[4], overlap=t[5], support=int(sc[0][5:]) if sc else 0)
    assert G.number_of_nodes() == nS and nS > 0, name
    p = f'{O}/smn_{name}.gexf'; nx.write_gexf(G, p)
    s = re.sub(r'lastmodifieddate="[^"]*"', 'lastmodifieddate="2026-11-21"', open(p).read()); open(p, 'w').write(s)
    summ[name] = dict(segments=nS, links=nL, gexf_nodes=G.number_of_nodes(), gexf_edges=G.number_of_edges(),
                      bundles=len({d['bundle'] for _, d in G.nodes(data=True) if 'bundle' in d}))
assert summ['pmapg']['segments'] < summ['mapg']['segments']
json.dump(summ, open(f'{O}/graph_export.json', 'w'), indent=1); print(json.dumps(summ, indent=1))
