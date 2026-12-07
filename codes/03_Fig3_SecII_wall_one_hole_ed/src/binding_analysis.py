"""Analysis of the results of wall_ed_driver.py: one-hole energies, their convergence in the cutoff D' (largest
weighted hop distance from the seed), the binding energies of a hole to a wall, and a rigid-band estimate of
the critical filling. Imports rigid_band.py (same folder).

Inputs:
  --prod  result file of the task set prod2 (.json snapshot or .jsonl with one line per task)
  --ring  result file of a second job with closed walls on cylinders (optional; not used in the paper and not
          part of this folder; the function analyze_ring is kept)
  --tag   label of the output file
Outputs: ../output/binding_analysis_<tag>.json and printed tables. The output file records the two input paths
as given on the command line (key inputs).

For every model (NN: t1 only; T123: t1, t2, t3) and parameter set, per (sector, K): the series of the lowest
eigenvalue over the subsets D' with the ratios of successive steps. Rule of function a3: the series is
extrapolated geometrically only if the steps keep one sign and the last ratio is < 0.5 and not larger than the
previous ratio (flag 'extrap'); otherwise the value at the largest D' is reported as the variational bound
(flag 'bound'). All eigenvalues are relative to the static energy of the seed, in units of t1.
  E_sp    = minimum over K of the bulk one-hole energy (seed 2J above the Neel state)
  E_w,min = lowest energy of the hole at the step (sector comp, seed 3J/2 above the straight empty wall)
  E_d,min = minimum over K of the hole on the straight wall (sector wall0, seed 3J/2 above the straight empty
            wall), from its K points by an even cosine interpolation
  B_comp  = J/2 + E_sp - E_w,min     binding energy of the hole at a step
  B_dim   = J/2 + E_sp - E_d,min     binding energy of the hole on a straight wall
Pair binding Delta = 2 E_sp - E_pair (K = 0, both density conventions): lower bound at the largest D' with its
last drift. Rigid band, two species only (band of the stepped wall filled up to the band of the straight wall),
no interaction between the holes, bulk-polaron reference and pair reference (with the lower-bound Delta); nu_c
per common D' and from the processed band values.
Closed walls (optional input): one and two holes on closed walls of length L (cylinders infinite along x).
Finite-L formation function (each nu = N_h/L has its own L):
       f(N_h/L; L) L = J L/2 + [E_static(seed) + lambda_min] - N_h (E_static(bulk hole) + E_sp)          (polaron)
                                                         ... - [2 (E_static(bulk hole) + E_sp) - Delta]  (pair, N_h = 2)
     E_static from the stored seed energies (units of J; two adjacent wall holes 2.5 J with the density term,
     0.75 J without; one wall hole 1.5 J / 0.5 J; bulk hole 2 J / 1 J), lambda_min = minimum over Ky of the lowest
     eigenvalue, per D' with drift ratios (no extrapolation where the ratio grows); E_sp and Delta from the
     infinite-lattice run at the same J.
Static references for the wall sectors: the comp seed is 3J/2 above the straight empty wall (its basis E_static is
relative to the stepped empty wall = straight + J/2), like the wall0 seed, so the two band sets are compared directly.
Usage: python3 src/binding_analysis.py --prod data/prod2_results.json.jsonl --tag T

Authors: see the paper.
"""
import sys, os, json, argparse, importlib.util, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location('rb', os.path.join(HERE, 'rigid_band.py'))
rb = importlib.util.module_from_spec(s); s.loader.exec_module(rb)
PI = np.pi
PAPER_J = 0.14 / 0.43


def load_results(path):
    if path.endswith('.jsonl'):
        out = []
        for line in open(path):
            try:
                out.append(json.loads(line))
            except Exception:
                pass
        return out
    return json.load(open(path))['results']


def a3(Es):
    Es = list(Es)
    if len(Es) < 3:
        return dict(value=Es[-1], err=(abs(Es[-1] - Es[-2]) if len(Es) > 1 else None), flag='bound', ratios=[])
    d = np.diff(Es)
    if np.all(np.abs(d) < 1e-12):
        return dict(value=Es[-1], err=0.0, flag='converged', ratios=[])
    if np.any(d == 0) or not (np.all(d > 0) or np.all(d < 0)):
        return dict(value=Es[-1], err=float(abs(d[-1])), flag='bound', ratios=[])
    r = (d[1:] / d[:-1]).tolist()
    ok = r[-1] < 0.5 and (len(r) < 2 or r[-1] <= r[-2])
    if not ok:
        return dict(value=Es[-1], err=float(abs(d[-1])), flag='bound', ratios=r)
    c = d[-1] * r[-1] / (1 - r[-1])
    return dict(value=float(Es[-1] + c), err=float(abs(c)), flag='extrap', ratios=r)


def cos_interp(Ks, Es):
    M = np.array([[np.cos(m * K) for m in range(len(Ks))] for K in Ks]); a = np.linalg.solve(M, np.array(Es))
    return lambda K: sum(a[m] * np.cos(m * np.asarray(K)) for m in range(len(a)))


def analyze_prod(res):
    groups = collections.defaultdict(list)
    for r in res:
        groups[(r['basis'].split('_')[0], round(r['t'][1], 4), round(r['t'][2], 4), round(r['J'], 8))].append(r)
    nus = np.linspace(0.002, 0.5, 2491)
    table = {}
    for g, rs in sorted(groups.items(), key=lambda x: (x[0][0], x[0][1], x[0][2], -x[0][3])):
        model, t2, t3, J = g
        ser = collections.defaultdict(dict); Zs = collections.defaultdict(dict); stat = {}
        for r in rs:
            if not r.get('E'):
                continue
            sec = r['basis'].split('_')[1]
            key = ('pair', r['density'], tuple(round(k / PI, 4) for k in r['K'])) if sec == 'pair' else \
                (sec, tuple(round(k / PI, 4) for k in r['K']))
            ser[key][r['D']] = r['E'][0]; Zs[key][r['D']] = (r.get('Z') or [None])[0]
            if sec == 'pair':
                stat[r['density']] = r['E_static'][str(r['density'])]
        conv = {k: dict(Ds=sorted(v), E=[v[D] for D in sorted(v)], **a3([v[D] for D in sorted(v)]),
                        Z_last=Zs[k][max(v)]) for k, v in ser.items()}
        bulkK = [k for k in conv if k[0] == 'bulk']
        compK = sorted([k for k in conv if k[0] == 'comp'], key=lambda k: -k[1][1])
        wallK = sorted([k for k in conv if k[0] == 'wall0'], key=lambda k: -k[1][1])
        if not (bulkK and compK and wallK):
            continue
        Esp = min(conv[k]['value'] for k in bulkK)
        Esp_flag = [conv[k]['flag'] for k in bulkK if conv[k]['value'] == Esp][0]

        def nu2(Esp_v, qv, Ew, Kw, Edw, shift=0.0):
            Ed = cos_interp(Kw, Edw)
            f2, nc, nd, _ = rb.f_two_species(J, Esp_v - shift, np.array(qv), np.array(Ew), Ed, nus)
            i = rb.first_zero(nus, f2)
            j = int(np.argmin(abs(nus - i))) if i == i else 0
            return float(i), float(nc[j]), float(nd[j]), float(min(Ed(np.linspace(-PI, PI, 4001))))
        rows = []
        common = sorted(set.intersection(*[set(conv[k]['Ds']) for k in bulkK + compK[:1] + wallK]))
        for D in common:
            cq = [k for k in compK if D in conv[k]['Ds']]
            qv = [1 - k[1][1] for k in cq]; Ew = [ser[k][D] for k in cq]
            Kw = [k[1][1] * PI for k in wallK]; Edw = [ser[k][D] for k in wallK]
            EspD = min(ser[k][D] for k in bulkK)
            n2, nc, nd, Edmin = nu2(EspD, qv, Ew, Kw, Edw)
            rows.append(dict(D=D, E_sp=EspD, E_w_min=Ew[0], E_d=Edmin, nu2_pol=n2, nu_comp=nc, nu_dim=nd, q_max=max(qv)))
        qv = [1 - k[1][1] for k in compK]; Ew = [conv[k]['value'] for k in compK]
        Kw = [k[1][1] * PI for k in wallK]; Edw = [conv[k]['value'] for k in wallK]
        n2, nc, nd, Edmin = nu2(Esp, qv, Ew, Kw, Edw)
        pair = {}
        for dens in (1, 0):
            pk = ('pair', dens, (0.0, 0.0))
            if pk in conv:
                st = stat[dens]
                binds = [2 * Esp - (st * J + e - (4.0 if dens else 2.0) * J) for e in conv[pk]['E']]
                pair[dens] = dict(Ds=conv[pk]['Ds'], binding=binds, lower_bound=binds[-1],
                                  last_drift=(binds[-1] - binds[-2]) if len(binds) > 1 else None, estimate=a3(binds))
        n2p = None
        if 1 in pair and pair[1]['lower_bound'] > 0:
            n2p = nu2(Esp, qv, Ew, Kw, Edw, shift=0.5 * pair[1]['lower_bound'])[0]
        B_comp = 0.5 * J + Esp - conv[compK[0]]['value']; B_dim = 0.5 * J + Esp - Edmin
        thr = conv[compK[0]]['value'] + 0.5 * J
        table[f"{model} t2={t2} t3={t3} J={J:.8f}"] = dict(
            model=model, t2=t2, t3=t3, J=J, E_sp=Esp, E_sp_flag=Esp_flag, E_w_min=conv[compK[0]]['value'],
            E_w_min_flag=conv[compK[0]]['flag'], E_d_min=Edmin, holon_kink_threshold=thr, dimer_binding=thr - Edmin,
            B_comp=B_comp, B_dim=B_dim, nu2_pol=n2, nu2_pol_species=(nc, nd), nu2_pair=n2p, pair=pair, rows=rows,
            series={str(k): v for k, v in conv.items()})
    return table


def analyze_ring(res, prod_table):
    groups = collections.defaultdict(lambda: collections.defaultdict(dict))
    stat = {}
    for r in res:
        if not r.get('E'):
            continue
        sec, L = r['basis'].split('_')[1], int(r['basis'].split('_')[2][1:])
        nh = 1 if sec == 'w1' else 2
        key = (nh, L, round(r['J'], 8), r['density'])
        groups[key][r['D']][round(r['K'][1] / PI * L / 2) if L else 0] = r['E'][0]
        stat[key] = r['E_static'][str(r['density'])]
    out = {}
    for key in sorted(groups):
        nh, L, J, dens = key
        byD = groups[key]
        Ds = sorted(byD)
        lam = [min(byD[D].values()) for D in Ds]
        Kmin = [min(byD[D], key=byD[D].get) for D in Ds]
        conv = a3(lam)
        # check: the top subsets use only Ky in {0, pi}; at the deepest subset with all
        # L/2 + 1 values of Ky, the lowest Ky must be 0 or pi (index 0 or L/2), otherwise the point is flagged
        allK = [D for D in Ds if len(byD[D]) == L // 2 + 1]
        Ky_check = None
        if allK:
            jmin = min(byD[allK[-1]], key=byD[allK[-1]].get)
            Ky_check = dict(D=allK[-1], j_min=jmin, ok=(jmin in (0, L // 2)))
        ref = [v for k, v in prod_table.items() if k.startswith('NN ') and abs(v['J'] - J) < 1e-7]
        rec = dict(N_h=nh, L=L, J=J, density=dens, Ds=Ds, lambda_min=lam, Ky_index_of_min=Kmin, conv=conv,
                   E_static_seed_J=stat[key], Ky_check=Ky_check)
        if ref:
            ref = ref[0]
            e_bulk = (2.0 if dens else 1.0) * J + ref['E_sp']
            wall_DE = [stat[key] * J + x for x in lam]
            fL_pol = [0.5 * J * L + w - nh * e_bulk for w in wall_DE]
            rec.update(Delta_E_wall=wall_DE, f_pol_per_site=[x / L for x in fL_pol], nu=nh / L,
                       f_pol_conv=a3([x / L for x in fL_pol]))
            if nh == 2 and dens in ref['pair']:
                Dl = ref['pair'][dens]['lower_bound']
                rec['f_pair_per_site'] = [(x + Dl) / L for x in fL_pol]
                rec['pair_binding_used'] = Dl
        out[f"Nh={nh} L={L} J={J:.8f} dens={dens}"] = rec
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--prod', required=True); ap.add_argument('--ring'); ap.add_argument('--tag', required=True)
    a = ap.parse_args()
    prod = analyze_prod(load_results(a.prod))
    print("== one-hole quantities, convergence and rigid band (two species, u = 0) ==")
    for k, v in prod.items():
        print(f"\n{k}: E_sp {v['E_sp']:+.6f} [{v['E_sp_flag']}]  E_w,min {v['E_w_min']:+.6f} [{v['E_w_min_flag']}]  "
              f"E_d,min {v['E_d_min']:+.6f}  dimer below holon+kink by {v['dimer_binding']:+.4f}  B_comp {v['B_comp']:.4f}  "
              f"B_dim {v['B_dim']:.4f}")
        for sk, c in v['series'].items():
            print(f"   {sk:34s} " + " ".join(f"D{D}:{e:+.6f}" for D, e in zip(c['Ds'], c['E'])) +
                  f"  r={[round(x, 2) for x in c['ratios']]} -> {c['value']:+.6f} [{c['flag']}]" +
                  (f" Z={c['Z_last']:.3f}" if c.get('Z_last') is not None else ""))
        for dens, p in v['pair'].items():
            print(f"   pair binding (density={dens}) lower bounds " + " ".join(f"D{D}:{b:+.4f}" for D, b in zip(p['Ds'], p['binding'])) +
                  f"  last drift {p['last_drift']:+.4f}  estimate {p['estimate']['flag']} {p['estimate']['value']:+.4f}")
        print("   nu_c two species, polaron ref, per D': " + " ".join(f"D{r['D']}:{r['nu2_pol']:.4f}" for r in v['rows']) +
              f" | processed bands {v['nu2_pol']:.4f} (composites {v['nu2_pol_species'][0]:.3f} + dimers {v['nu2_pol_species'][1]:.3f})"
              + (f" | pair ref (lower-bound Delta) {v['nu2_pair']:.4f}" if v['nu2_pair'] else ""))
    ring = {}
    if a.ring:
        ring = analyze_ring(load_results(a.ring), prod)
        print("\n== closed walls (finite L; nu = N_h/L; NOT thermodynamic nu_c) ==")
        for k, v in ring.items():
            kc = v['Ky_check']
            kcs = (f"  Ky check (D'{kc['D']}, all Ky): j_min={kc['j_min']} {'OK' if kc['ok'] else 'FLAG: lowest Ky not 0 or pi'}"
                   if kc else "  Ky check: no all-Ky subset")
            line = (f"{k}: lambda_min " + " ".join(f"D{D}:{x:+.6f}" for D, x in zip(v['Ds'], v['lambda_min'])) +
                    f"  r={[round(x, 2) for x in v['conv']['ratios']]} [{v['conv']['flag']}]  Ky* index {v['Ky_index_of_min']}"
                    + kcs)
            if 'f_pol_per_site' in v:
                line += f"\n      f(nu={v['nu']:.4f}; L={v['L']}) polaron ref per D': " + " ".join(f"{x:+.5f}" for x in v['f_pol_per_site'])
                if 'f_pair_per_site' in v:
                    line += f"  | pair ref (Delta >= {v['pair_binding_used']:.4f}): " + " ".join(f"{x:+.5f}" for x in v['f_pair_per_site'])
            print(line)
    os.makedirs(os.path.join(HERE, '..', 'output'), exist_ok=True)
    p = os.path.join(HERE, '..', 'output', f'binding_analysis_{a.tag}.json')
    with open(p + '.tmp', 'w') as f:
        json.dump(dict(prod=prod, ring=ring, inputs=dict(prod=a.prod, ring=a.ring)), f, indent=1,
                  default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else str(x))
    os.replace(p + '.tmp', p)
    print('\nsaved', p)
