"""RYA-1436: count relativistic (jj-coupled) CSFs per J and parity for a GRASP-style expansion, without GRASP.

GRASP's CSF count for one configuration and total J equals the number of states with total M = J minus
those with M = J + 1, summed over every way of splitting each nl subshell into its j = l -/+ 1/2 parts.
That is exact. For one subshell (j, N) the M distribution is the number of N-subsets of
{-j..j} with a given sum, computed by dynamic programming.

An expansion follows rcsfgenerate's rules: reference configurations, an inactive closed core, an active
orbital set given by n_max per l, and at most `nexc` electrons moved from the reference's active
occupied orbitals into the active set. Only CSFs with the references' parity are kept.
rcsfinteract (which removes CSFs that do not interact with the reference) is NOT applied: counts are an
upper bound, and the O work measured rcsfinteract keeping 57-82% (RYA-1354 v48-v52).
"""
import argparse
import itertools
import json
from collections import Counter, defaultdict
from functools import lru_cache

L = 'spdfghik'


def parse_nl(s):
    return int(s[:-1]), L.index(s[-1])


@lru_cache(maxsize=None)
def subshell_m(twoj, n):
    """Counter: 2M -> number of N-electron states of one jj subshell (2j+1 magnetic substates)."""
    ms = list(range(-twoj, twoj + 1, 2))
    dp = [Counter({0: 1})] + [Counter() for _ in range(n)]
    for m in ms:
        for k in range(min(n, len(ms)), 0, -1):
            for s, c in dp[k - 1].items():
                dp[k][s + m] += c
    return dict(dp[n])


def convolve(a, b):
    out = defaultdict(int)
    for x, cx in a.items():
        for y, cy in b.items():
            out[x + y] += cx * cy
    return out


@lru_cache(maxsize=None)
def nl_m(l, n):
    """M distribution of one nonrelativistic nl^N, summed over its relativistic splits."""
    if l == 0:
        return subshell_m(1, n)
    cap_m, cap_p = 2 * l, 2 * l + 2
    tot = defaultdict(int)
    for nm in range(max(0, n - cap_p), min(n, cap_m) + 1):
        for k, v in convolve(subshell_m(2 * l - 1, nm), subshell_m(2 * l + 1, n - nm)).items():
            tot[k] += v
    return dict(tot)


def config_csfs(conf):
    """conf: tuple of (l, N) for open subshells. Returns dict 2J -> CSF count."""
    m = {0: 1}
    for l, n in conf:
        if 0 < n < 2 * (2 * l + 1):
            m = convolve(m, nl_m(l, n))
    out = {}
    for twoM in sorted(m):
        if twoM >= 0:
            c = m[twoM] - m.get(twoM + 2, 0)
            if c:
                out[twoM] = c
    return out


def parity(occ):
    return sum(parse_nl(o)[1] * n for o, n in occ.items()) % 2


def active_set(nmax_by_l):
    orbs = []
    for l, nmax in enumerate(nmax_by_l):
        for n in range(l + 1, nmax + 1):
            orbs.append(f'{n}{L[l]}')
    return orbs


def expand(refs, core, active, nexc, max_holes=None):
    """Configurations reachable from each reference by moving <= nexc electrons from its non-core
    occupied orbitals into the active set (rcsfgenerate semantics). Returns a set of frozen occupations."""
    confs = set()
    cap = {o: 2 * (2 * parse_nl(o)[1] + 1) for o in active}
    for ref in refs:
        for o in ref:
            cap.setdefault(o, 2 * (2 * parse_nl(o)[1] + 1))
        par = parity(ref)
        src = [o for o in ref if o not in core]
        frontier = {tuple(sorted(ref.items()))}
        seen = set(frontier)
        for _ in range(nexc):
            nxt = set()
            for f in frontier:
                occ = dict(f)
                for a in src:
                    if occ.get(a, 0) == 0:
                        continue
                    for b in active:
                        if b == a or occ.get(b, 0) >= cap[b]:
                            continue
                        new = dict(occ)
                        new[a] -= 1
                        new[b] = new.get(b, 0) + 1
                        new = {k: v for k, v in new.items() if v}
                        t = tuple(sorted(new.items()))
                        if t not in seen:
                            seen.add(t)
                            nxt.add(t)
            frontier = nxt
        # GRASP's excitation count is measured against the reference occupation, so electrons may only
        # leave 'src' orbitals; electrons moved twice still count as <= nexc moves from the reference.
        for t in seen:
            occ = dict(t)
            moved = sum(max(0, ref.get(o, 0) - occ.get(o, 0)) for o in ref)
            holes_ok = all(ref.get(o, 0) - occ.get(o, 0) <= k for o, k in (max_holes or {}).items())
            if moved <= nexc and parity(occ) == par and holes_ok:
                confs.add(t)
    return confs


def count(refs, core, active, nexc, twoj_range=None, max_holes=None):
    per_j = Counter()
    for t in expand(refs, core, active, nexc, max_holes):
        conf = tuple((parse_nl(o)[1], n) for o, n in t)
        for twoJ, c in config_csfs(conf).items():
            if twoj_range is None or twoj_range[0] <= twoJ <= twoj_range[1]:
                per_j[twoJ] += c
    return dict(sorted(per_j.items()))


def parse_conf(s):
    """'3d6.4s2' -> {'3d': 6, '4s': 2}"""
    out = {}
    for part in s.split('.'):
        i = next(k for k, ch in enumerate(part) if ch.isalpha())
        out[part[:i + 1]] = int(part[i + 1:] or 1)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--refs', required=True, help="comma list, e.g. '3d6.4s2,3d7.4s'")
    ap.add_argument('--core', default='1s,2s,2p,3s,3p')
    ap.add_argument('--closed', default='1s2.2s2.2p6.3s2.3p6', help='closed shells added to every reference')
    ap.add_argument('--nmax', required=True, help="n_max per l, e.g. '6,6,6,5' for s,p,d,f")
    ap.add_argument('--nexc', type=int, default=2)
    args = ap.parse_args()
    closed = parse_conf(args.closed) if args.closed else {}
    refs = [{**closed, **parse_conf(r)} for r in args.refs.split(',')]
    core = set(args.core.split(',')) if args.core else set()
    act = active_set([int(x) for x in args.nmax.split(',')])
    per = count(refs, core, act, args.nexc)
    print(json.dumps(dict(refs=args.refs, core=sorted(core), active=act, nexc=args.nexc,
                          n_configs=len(expand(refs, core, act, args.nexc)),
                          csfs_by_J={f'{k / 2:g}': v for k, v in per.items()}, total=sum(per.values()),
                          largest_block=max(per.values()) if per else 0), indent=1))


if __name__ == '__main__':
    main()
