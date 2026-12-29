"""Construct and verify two families of messenger and helper schedules.

Python 3.10+ and stdlib. Optional --check-generator uses ../submitted.py and NumPy.
Run in an extracted copy. The only outputs are CSVs in this folder.
"""
import argparse
import csv
import itertools
import json
from pathlib import Path
import sys

D = Path(__file__).resolve().parent
E = range(6)
I = 'I' * 8
spec = json.loads((D.parent/'distance.json').read_text(encoding='utf-8-sig'))
bars = spec['Xbars'] + spec['Zbars']
stab = spec['stabilizers']
# 36 bits (LSB-first) from the deterministic supplied H13 generator. A syndrome
# row gives the commutation bit with each logical X then Z error in each well.
H = [0x31c5105, 0x61410c1, 0x1c4106001, 0x1430c7002, 0x42002083,
     0x1030030c7, 0x28e18418, 0x38220c20, 0xe10430008, 0x3f4d1e011,
     0x428028a38, 0x810010430, 0xf46a7aa]

def write(name, rows):
    with (D/name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def prod(ops):
    """Exact Hermitian-letter Pauli multiplication, (exponent of i, string)."""
    a, v = ops[0]
    for b, w in ops[1:]:
        assert len(v) == len(w)
        a += b
        out = ''
        for x, y in zip(v, w):
            if x == y:
                out += 'I'
            elif 'I' in (x, y):
                out += y if x == 'I' else x
            else:
                out += next(iter(set('XYZ') - {x, y}))
                a += 1 if x+y in ('XY','YZ','ZX') else -1
        v = out
    return a % 4, v

def anti(v, w):
    assert len(v) == len(w)
    return sum(a != b and 'I' not in (a,b) for a,b in zip(v,w)) % 2

def solve_local(w):
    # At each well, choose minimum supports while enforcing that the product
    # of the 13 local representatives has no Pauli residue, even off code space.
    inner = [prod([(0,I)]+[(0,s) for j,s in enumerate(stab) if k>>j & 1])
             for k in range(32)]
    dp = {I: []}
    for h in H:
        p = prod([(0,I)] + [(0,b) for i,b in enumerate(bars)
                            if h >> (6*w+(i+3)%6) & 1])
        candidates = [prod([p,t])[1] for t in inner]
        top = max(s.count('I') for s in candidates)
        best = [s for s in candidates if s.count('I') == top]
        new = {}
        for v, path in dp.items():
            for q in best:
                z = prod([(0,v),(0,q)])[1]
                new.setdefault(z, path+[q])
        dp = new
    return dp[I]

def get_rows():
    with (D.parent/'checks.csv').open(encoding='utf-8-sig') as f:
        r1 = {int(r['check']):(r['sign'],tuple(r['well'+str(w)] for w in E))
              for r in csv.DictReader(f)}
    parts = [solve_local(w) for w in E]
    rev = {i+1:('+',tuple(p[i] for p in parts)) for i in range(13)}
    for i,(sign, row) in rev.items():
        logical = sum(anti(b, row[w]) << (w*6+j) for w in E for j,b in enumerate(bars))
        assert logical == H[i-1]
    return {'R1':r1, 'Rev2':rev}

def verify_rows(rows):
    # For Rev2, all + signs define one specific new sector. These are not
    # signs or physical representatives provided by the submission.
    assert sorted(rows) == list(range(1,14))
    signed = []
    routes = {}
    for i,(sign,row) in rows.items():
        assert sign in ('+','-') and row.count(I) == 1
        assert all(8-v.count('I') <= 4 and not any(anti(v,g) for g in stab)
                   for v in row)
        signed.append((2*int(sign=='-'),''.join(row)))
        routes[i] = tuple(e for e in E if row[e] != I and row[(e+1)%6] != I)
        assert len(routes[i]) == 4
    assert all(not anti(a,b) for (_,a),(_,b) in itertools.combinations(signed,2))
    assert prod(signed) == (0, I*6)
    return routes

def assign(task, count):
    """Assign each edge's row IDs to slots without double-using one helper."""
    per_edge = [[r for r,t in task.items() if e in t] for e in E]
    assert max(map(len,per_edge)) <= count
    def dfs(cols):
        if len(cols) == 6:
            if all(a != b or not a for a,b in zip(cols[0],cols[-1])):
                return list(zip(*cols))
            return None
        ids = per_edge[len(cols)]
        for perm in itertools.permutations(ids+[0]*(count-len(ids))):
            if cols and any(a == b and a for a,b in zip(cols[-1],perm)):
                continue
            remaining = dfs(cols+[perm])
            if remaining:
                return remaining
        return None
    waves = dfs([])
    assert waves is not None
    return waves

# Three groups of rows to read after each batch of messenger waves.
# In the nine-wave construction only, pre-apply two row-6 links in batch one.
batches = {
    ('R1',9):   ((1,2,5,9), (3,6,7,10,11), (4,8,12,13)),
    ('Rev2',9): ((1,2,3,5), (4,6,7,9,11), (8,10,12,13)),
    ('R1',10):  ((1,2,5,9), (3,6,7,11), (4,8,10,12,13)),
    ('Rev2',10):((1,2,3,5), (4,6,7,8), (9,10,11,12,13)),
}

def make(tag, n, rows, routes, tables):
    plan = batches[tag,n]
    carry = {'R1':(0,5), 'Rev2':(4,5)}[tag] if n==9 else ()
    assert set(carry) <= set(routes[6])
    links = set()
    live = [{} for _ in E]     # at each well, map row to physical helper 1..5
    loaded = set()
    read = set()
    wave = 0
    peak = 0
    max_parallel = 0
    for stage,ready in enumerate(plan,1):
        description = dict(basis=tag, total_waves=n, batch=stage)
        tasks = {r:routes[r] for r in ready}
        if carry and stage == 1:
            tasks[6] = carry
        elif carry and stage == 2:
            tasks[6] = [e for e in routes[6] if e not in carry]
        for seq in assign(tasks, 3 if stage < 3 else n-6):
            wave += 1
            used = set()
            tables['waves'].append(dict(**description, wave=wave,
                                         **{f'e{e}{(e+1)%6}':seq[e] for e in E}))
            for e,r in enumerate(seq):
                if not r:
                    continue
                assert r not in read and e in routes[r] and (r,e) not in links
                links.add((r,e))
                pair = {}
                for side,w in zip(('left','right'),(e,(e+1)%6)):
                    if r not in live[w]:
                        assert (w,r) not in loaded
                        loaded.add((w,r))
                        free = set(range(1,6)) - set(live[w].values())
                        assert free
                        live[w][r] = min(free)
                    h = live[w][r]
                    assert (w,h) not in used
                    used.add((w,h))
                    pair[side+'_well'] = w
                    pair[side+'_helper'] = h
                tables['links'].append(dict(**description, wave=wave,
                                            edge=e, check=r, **pair))
            peak = max(peak,max(map(len,live)))
            max_parallel = max(max_parallel, max(sum(k==w for k,h in used) for w in E))
        for r in ready:
            # Four sequential layers per row. A helper controls at most one
            # physical data Pauli in its own well per layer. Read as a batch.
            assert r not in read and all((r,e) in links for e in routes[r])
            sign, row = rows[r]
            for w,v in enumerate(row):
                if v == I:
                    assert r not in live[w]
                    continue
                assert r in live[w]
                contact = [(i,b) for i,b in enumerate(v) if b!='I']
                for layer,(ion,b) in enumerate(contact,1):
                    tables['data_contacts'].append(dict(**description,
                         after_wave=wave, check=r, layer=layer, well=w,
                         helper=live[w][r], data_ion=ion, pauli=b))
        for r in ready:
            read.add(r)
            for w in E:
                if r in live[w]:
                    tables['readout'].append(dict(**description, after_wave=wave,
                        check=r, well=w, helper=live[w].pop(r)))
        if stage == 1 and carry:
            assert {(w,r) for w in E for r in live[w]} == {
                (w,6) for e in carry for w in (e,(e+1)%6)}
        else:
            assert not any(live)
    assert wave==n and read==set(rows) and len(loaded)==65
    assert links=={(r,e) for r in routes for e in routes[r]} and len(links)==52
    counts = [sum(k==e for r,k in links) for e in E]
    assert max(counts) == 9 and peak==5 and max_parallel==2
    print(tag,n,'waves | edge loads',counts,'| max helpers',peak,
          '| max simultaneous boundary gates in a well',max_parallel)

def ideal_branch_check():
    # Exhaust the 4 pairs' 8 Z readout bits. The common amplitude is
    # independent of each helper bit. A Bell endpoint receives its helper's
    # CNOT, so its initial bit is observed bit XOR helper bit. Both initial
    # bits must agree on that edge. Exactly two complementary strings survive.
    for outcome in itertools.product(range(2), repeat=8):
        agree = [b for b in itertools.product(range(2),repeat=5)
                 if all((b[i]^outcome[2*i]) == (b[i+1]^outcome[2*i+1])
                        for i in range(4))]
        assert len(agree)==2 and all(x!=y for x,y in zip(*agree))

def staggered(tables):
    """Phase offset within each batch. Verify no shared-well contact overlaps.

    Times are in microseconds, with t=0 at cycle start and a flagged inner
    pass first. The last phase is one cooling service. Assumed charge only.
    """
    for (tag,n),plan in batches.items():
        for skew in (0,35,200):
            t = 2870
            parallel = 0
            occupied = [[] for _ in E]
            matches = lambda ln: ln['basis']==tag and ln['total_waves']==n
            for stage,ready in enumerate(plan,1):
                block = [ln for ln in tables['links'] if matches(ln) and ln['batch']==stage]
                first = min(ln['wave'] for ln in block)
                ends = []
                for ln in block:
                    e = ln['edge']
                    start = t + (ln['wave']-first)*680 + skew*(e%2)
                    a,b = start+270,start+305
                    assert all(start>=old for old in occupied[e])
                    occupied[e].append(start+680)
                    ends.append(start+680)
                    for w in (e,(e+1)%6):
                        other = [q for q in tables['contact_clock'] if matches(q)
                                 and q['skew_us']==skew and q['well']==w]
                        parallel += sum(q['gate_start_us']<b and a<q['gate_end_us']
                                        for q in other)
                        tables['contact_clock'].append(dict(basis=tag,total_waves=n,
                            skew_us=skew,batch=stage,wave=ln['wave'],edge=e,
                            check=ln['check'],well=w,pair_start_us=start,
                            gate_start_us=a,gate_end_us=b,pair_free_us=start+680))
                t = max(ends) + len(ready)*4*35 + 175
            t += 7736
            assert (parallel==0) == (skew!=0)
            assert t == 2870+680*n+3*skew+2345+7736
            tables['timing'].append(dict(basis=tag,total_waves=n,skew_us=skew,
                overlapping_gate_pairs_in_one_well=parallel,
                total_us=t,slack_to_20ms_us=20000-t))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-generator', action='store_true')
    if parser.parse_args().check_generator:
        sys.path.insert(0,str(D.parent))
        from submitted import build_balanced_52link_basis
        matrix = build_balanced_52link_basis()[1]
        assert H == [sum(int(x)<<j for j,x in enumerate(r)) for r in matrix]
        print('Submitted generator matches all 13 rows')
    ideal_branch_check()
    tables = {name:[] for name in ('physical_rows','waves','links','data_contacts',
                                    'readout','contact_clock','timing')}
    for tag,rows in get_rows().items():
        routes = verify_rows(rows)
        for r,(sign,v) in rows.items():
            tables['physical_rows'].append(dict(basis=tag,check=r,sign=sign,
                 **{f'well{w}':v[w] for w in E}))
        for n in (9,10):
            make(tag,n,rows,routes,tables)
            matches = lambda x: x['basis']==tag and x['total_waves']==n
            assert sum(map(matches,tables['data_contacts'])) == (208 if tag=='R1' else 254)
            assert sum(map(matches,tables['readout'])) == 65
    staggered(tables)
    for name,rows in tables.items():
        write(name+'.csv',rows)

if __name__ == '__main__':
    main()

