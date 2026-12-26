#!/usr/bin/env python3
"""molrs::topology の参照値を採取する (JSON Lines: {"s": SMILES, "v": {名前: 値|null}})。

    uv venv venv && uv pip install --python venv/bin/python rdkit mordredcommunity networkx numpy
    venv/bin/python tools/topological_oracle.py < smiles.txt > reference.jsonl
    # tests/topological_gate.rs のフィクスチャを作り直す場合
    venv/bin/python tools/topological_oracle.py < smiles.txt | gzip -9n > corpus/topological_indices.jsonl.gz

値の出所は 3 つ:
  1. mordred  — 同名の記述子が全て対象
  2. RDKit    — Chi*/Kappa*/Phi/Ipc/E-state の極値など
  3. この中の参照実装 — 上の 2 つにない指数。Rust 側とは独立に、効率を無視して
     定義式をそのまま networkx / numpy で書いたもの
"""

import json
import math
import sys
import warnings
from functools import lru_cache
from itertools import combinations

import networkx as nx
import numpy as np
from mordred import Calculator, ExtendedTopochemicalAtom, InformationContent, _atomic_property, descriptors
from rdkit import Chem, RDLogger
from rdkit.Chem import GraphDescriptors, rdMolDescriptors
from rdkit.Chem.EState import EStateIndices

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")
np.seterr(all="ignore")

FAMILIES = """ABCIndex AdjacencyMatrix Autocorrelation BCUT BalabanJ BaryszMatrix BertzCT Chi
DetourMatrix DistanceMatrix EState EccentricConnectivityIndex ExtendedTopochemicalAtom
FragmentComplexity InformationContent KappaShapeIndex MolecularDistanceEdge MolecularId PathCount
TopologicalCharge TopologicalIndex VertexAdjacencyInformation WalkCount WienerIndex
ZagrebIndex""".split()

# mordred は IC 系をケクレ形で計算し、値がケクレ構造の選び方に依存する。
# molrs は芳香族結合を独立の種別とするので、オラクル側もそれに合わせる。
InformationContent.InformationContentBase.kekulize = False


def modified_ic(self, iAgs):
    """MIC の原子量を、RDKit ではなく mordred の他の記述子と同じ CRC の表から取る。"""
    ids, sizes = iAgs
    w = [_atomic_property.mass[self.mol.GetAtomWithIdx(int(i)).GetAtomicNum()] for i in ids]
    return InformationContent.shannon_entropy(sizes, np.array(w))


InformationContent.ModifiedIC.calculate = modified_ic


def fewest_cc_doubles(mol):
    """芳香族部分のケクレ形のうち C=C が最少のものの (現在の C=C 数 - 最少数)。"""
    aromatic = [b for b in mol.GetBonds() if b.GetIsAromatic()]
    double = [b for b in aromatic if b.GetBondType() == Chem.BondType.DOUBLE]
    vs = frozenset(i for b in double for i in (b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
    cost = {}
    for b in aromatic:
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        cc = b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum() == 6
        cost.setdefault(i, {})[j] = cost.setdefault(j, {})[i] = int(cc)

    @lru_cache(maxsize=None)
    def go(rest):
        if not rest:
            return 0
        v = min(rest, key=lambda x: (sum(u in rest for u in cost[x]), x))
        return min((w + go(rest - {u, v}) for u, w in cost[v].items() if u in rest),
                   default=math.inf)

    now = sum(cost[b.GetBeginAtomIdx()][b.GetEndAtomIdx()] for b in double)
    return now - go(vs)


class WithoutHydrogens:
    """末尾の H を k 個除いたものとして振る舞う分子 (EtaEpsilon が使う分だけ)。"""

    def __init__(self, mol, k):
        self.atoms = list(mol.GetAtoms())
        self.atoms = self.atoms[: len(self.atoms) - k]
        self.mol = mol

    def GetAtoms(self):
        return self.atoms

    def GetNumAtoms(self):
        return len(self.atoms)


# ETA_epsilon_4 の「飽和」構造もケクレ形の選び方に依存するので、C=C 最少の形に固定する
_alter = ExtendedTopochemicalAtom.AlterMolecule.calculate


def alter_molecule(self):
    new = _alter(self)
    if self._saturated:
        new = WithoutHydrogens(new, 2 * fewest_cc_doubles(self.mol))
    return new


ExtendedTopochemicalAtom.AlterMolecule.calculate = alter_molecule


def mordred_calculator():
    calc = Calculator()
    for name in FAMILIES:
        calc.register(getattr(descriptors, name), ignore_3D=True)
    keep = [d for d in calc.descriptors if "Gasteiger" not in repr(d)]
    # Gasteiger 電荷で重み付けした記述子は位相指数ではないので対象外
    keep = [d for d in keep if not is_charge(str(d))]
    return Calculator(keep)


def is_charge(name):
    return name.startswith("BCUTc-") or (
        name.lstrip("A").startswith(("ATSC", "TSC", "MATS", "GATS")) and name.endswith("c")
    )


def number(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def rdkit_values(mol):
    v = {}
    for name in ("Chi0v", "Chi1v", "Chi2v", "Chi3v", "Chi4v", "Chi0n", "Chi1n", "Chi2n", "Chi3n",
                 "Chi4n", "HallKierAlpha", "Kappa1", "Kappa2", "Kappa3", "Phi"):
        v[name] = getattr(rdMolDescriptors, "Calc" + name)(mol)
    v["Chi0"] = GraphDescriptors.Chi0(mol)
    v["Chi1"] = GraphDescriptors.Chi1(mol)
    v["BalabanJ_BO"] = GraphDescriptors.BalabanJ(mol)
    v["Ipc"] = GraphDescriptors.Ipc(mol)
    v["AvgIpc"] = GraphDescriptors.AvgIpc(mol)
    es = EStateIndices(mol)
    v["MaxEStateIndex"], v["MinEStateIndex"] = max(es), min(es)
    v["MaxAbsEStateIndex"], v["MinAbsEStateIndex"] = max(abs(es)), min(abs(es))
    v["SumEStateIndex"] = sum(es)
    return v


def shannon(ws):
    ws = [w for w in ws if w > 0]
    t = sum(ws)
    return -sum(w / t * math.log2(w / t) for w in ws)


def counts(xs):
    xs = list(xs)
    return [xs.count(x) for x in set(xs)]


def matchings(edges):
    """m(G) = m(G - e) + m(G - u - v)"""
    @lru_cache(maxsize=None)
    def go(es):
        if not es:
            return 1
        # 連結成分に分けて積を取る
        g = nx.Graph(list(es))
        comps = list(nx.connected_components(g))
        if len(comps) > 1:
            r = 1
            for c in comps:
                r *= go(frozenset(e for e in es if e[0] in c))
            return r
        hub = max(g, key=g.degree)
        e = next(e for e in sorted(es) if hub in e)
        return go(es - {e}) + go(frozenset(f for f in es if not set(f) & set(e)))
    return go(frozenset(edges))


def independent_sets(g):
    """i(G) = i(G - v) + i(G - N[v])"""
    @lru_cache(maxsize=None)
    def go(vs):
        if not vs:
            return 1
        sub = g.subgraph(vs)
        comps = list(nx.connected_components(sub))
        if len(comps) > 1:
            r = 1
            for c in comps:
                r *= go(frozenset(c))
            return r
        v = max(sorted(vs), key=sub.degree)
        return go(vs - {v}) + go(vs - {v} - set(sub[v]))
    return go(frozenset(g))


def perfect_matchings(g):
    @lru_cache(maxsize=None)
    def go(vs):
        if not vs:
            return 1
        v = min(vs, key=lambda x: (sum(1 for u in g[x] if u in vs), x))
        return sum(go(vs - {v, u}) for u in g[v] if u in vs)
    return go(frozenset(g))


def spectrum(out, suffix, M, G, leading=True):
    n = len(M)
    w, V = np.linalg.eigh(M)
    out[f"SpAbs_{suffix}"] = abs(w).sum()
    out[f"SpMax_{suffix}"] = w.max()
    out[f"SpDiam_{suffix}"] = w.max() - w.min()
    out[f"SpAD_{suffix}"] = abs(w - w.mean()).sum()
    out[f"SpMAD_{suffix}"] = abs(w - w.mean()).mean()
    out[f"LogEE_{suffix}"] = np.logaddexp.reduce(np.append(w, 0.0))
    if leading:
        v = abs(V[:, w.argmax()])
        vr = sum((v[a] * v[b]) ** -0.5 for a, b in G.edges)
        out[f"VE1_{suffix}"] = v.sum()
        out[f"VE2_{suffix}"] = v.mean()
        out[f"VE3_{suffix}"] = np.log(0.1 * n * v.sum())
        out[f"VR1_{suffix}"] = vr
        out[f"VR2_{suffix}"] = vr / n
        out[f"VR3_{suffix}"] = np.log(0.1 * n * vr)


def longest_path_lengths(G):
    n = len(G)
    T = np.zeros((n, n))
    def go(s, u, seen):
        T[s, u] = max(T[s, u], len(seen) - 1)
        for v in G[u]:
            if v not in seen:
                go(s, v, seen | {v})
    for s in G:
        go(s, s, {s})
    return T


def reference_values(mol):
    """連結な水素省略グラフの指数を定義どおりに計算する。"""
    G = nx.Graph()
    G.add_nodes_from(range(mol.GetNumAtoms()))
    G.add_edges_from((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds())
    n, m = G.number_of_nodes(), G.number_of_edges()
    A = nx.to_numpy_array(G, nodelist=range(n))
    D = np.array(nx.floyd_warshall_numpy(G, nodelist=range(n)))
    E = list(G.edges)
    P = list(combinations(range(n), 2))
    d = A.sum(0)
    sig = D.sum(0)
    ecc = D.max(0)
    diam = D.max()
    nonadj = [(i, j) for i, j in P if not A[i, j]]
    ln, sq = np.log, np.sqrt
    v = {}

    def es(name, f, x=d):
        v[name] = sum(f(float(x[a]), float(x[b])) for a, b in E)

    def ps(name, f):
        v[name] = sum(f(D[i, j]) for i, j in P)

    # 次数
    v["Forgotten"] = (d**3).sum()
    v["YIndex"] = (d**4).sum()
    es("HyperZagreb1", lambda a, b: (a + b) ** 2)
    es("HyperZagreb2", lambda a, b: (a * b) ** 2)
    es("ReducedZagreb2", lambda a, b: (a - 1) * (b - 1))
    es("AugmentedZagreb", lambda a, b: np.float64(a * b) ** 3 / np.float64(a + b - 2) ** 3)
    v["ZagrebCoindex1"] = sum(d[i] + d[j] for i, j in nonadj)
    v["ZagrebCoindex2"] = sum(d[i] * d[j] for i, j in nonadj)
    v["ForgottenCoindex"] = sum(d[i] ** 2 + d[j] ** 2 for i, j in nonadj)
    v["Lanzhou"] = sum(d[i] ** 2 * (n - 1 - d[i]) for i in range(n))
    v["LnMultZagreb1"] = ln(d**2).sum()
    es("LnMultZagreb2", lambda a, b: ln(a * b))
    es("LnMultSumZagreb1", lambda a, b: ln(a + b))
    v["LnNarumiKatayama"] = ln(d).sum()
    v["NarumiGeometric"] = np.prod(d ** (1 / n))
    v["InverseDegree"] = (1 / d).sum()
    es("Randic", lambda a, b: 1 / sq(a * b))
    es("ReciprocalRandic", lambda a, b: sq(a * b))
    es("ReducedReciprocalRandic", lambda a, b: sq((a - 1) * (b - 1)))
    es("SumConnectivity", lambda a, b: 1 / sq(a + b))
    es("Harmonic", lambda a, b: 2 / (a + b))
    es("GeometricArithmetic", lambda a, b: sq(a * b) / ((a + b) / 2))
    es("ArithmeticGeometric", lambda a, b: ((a + b) / 2) / sq(a * b))
    es("InverseSumIndeg", lambda a, b: 1 / (1 / a + 1 / b))
    es("SymmetricDivisionDeg", lambda a, b: a / b + b / a)
    es("Sombor", lambda a, b: sq(a**2 + b**2))
    es("ReducedSombor", lambda a, b: sq((a - 1) ** 2 + (b - 1) ** 2))
    k = 2 * m / n
    es("AverageSombor", lambda a, b: sq((a - k) ** 2 + (b - k) ** 2))
    es("ModifiedSombor", lambda a, b: 1 / sq(a**2 + b**2))
    es("EllipticSombor", lambda a, b: (a + b) * sq(a**2 + b**2))
    es("EulerSombor", lambda a, b: sq(a**2 + b**2 + a * b))
    es("Nirmala", lambda a, b: sq(a + b))
    es("Gourava1", lambda a, b: a + b + a * b)
    es("Gourava2", lambda a, b: a * a * b + a * b * b)
    es("HyperGourava1", lambda a, b: (a + b + a * b) ** 2)
    es("HyperGourava2", lambda a, b: (a * a * b + a * b * b) ** 2)
    es("SumConnGourava", lambda a, b: 1 / sq(a + b + a * b))
    es("ProductConnGourava", lambda a, b: sq((a + b) * a * b))
    L = nx.line_graph(G)
    v["Platt"] = 2 * L.number_of_edges()
    v["GordonScantlebury"] = L.number_of_edges()
    es("Albertson", lambda a, b: abs(a - b))
    es("Sigma", lambda a, b: (a - b) ** 2)
    v["TotalIrregularity"] = sum(abs(d[i] - d[j]) for i, j in P)
    v["DegreeVariance"] = np.var(d)
    v["DegreeDeviation"] = abs(d - d.mean()).sum()
    v["CollatzSinogowitz"] = np.linalg.eigvalsh(A).max() - d.mean()
    es("IRDIF", lambda a, b: abs(a / b - b / a))
    es("IRL", lambda a, b: abs(ln(a / b)))
    es("IRLU", lambda a, b: abs(a - b) / min(a, b))
    es("IRLF", lambda a, b: abs(a - b) / sq(a * b))
    es("IRLA", lambda a, b: 2 * abs(a - b) / (a + b))
    es("IRA", lambda a, b: (1 / sq(a) - 1 / sq(b)) ** 2)
    es("IRGA", lambda a, b: ln((a + b) / (2 * sq(a * b))))
    es("IRB", lambda a, b: (sq(a) - sq(b)) ** 2)
    S = A @ d
    v["NeighborhoodZagreb1"] = (S**2).sum()
    v["NeighborhoodForgotten"] = (S**3).sum()
    es("NeighborhoodZagreb2", lambda a, b: a * b, S)
    es("NeighborhoodRandic", lambda a, b: 1 / sq(a * b), S)
    es("NeighborhoodHarmonic", lambda a, b: 2 / (a + b), S)
    es("NeighborhoodSumConnectivity", lambda a, b: 1 / sq(a + b), S)
    es("ABC4", lambda a, b: sq((a + b - 2) / (a * b)), S)
    es("GA5", lambda a, b: 2 * sq(a * b) / (a + b), S)
    es("Sanskruti", lambda a, b: np.float64(a * b) ** 3 / np.float64(a + b - 2) ** 3, S)
    v["Cyclomatic"] = len(nx.cycle_basis(G))

    # 距離
    W = nx.wiener_index(G)
    ps("HyperWiener", lambda x: (x + x * x) / 2)
    v["AverageWiener"] = W / np.float64(len(P))
    v["ReverseWiener"] = n * (n - 1) * diam / 2 - W
    ps("ComplementaryWiener", lambda x: diam + 1 - x)
    ps("ReciprocalComplementaryWiener", lambda x: 1 / (diam + 1 - x))
    ps("Harary", lambda x: 1 / x)
    ps("Harary2", lambda x: 1 / x**2)
    ps("TratchStankevichZefirov", lambda x: x * (x + 1) * (x + 2) / 6)
    ps("WienerHalf", lambda x: x**0.5)
    ps("WienerSquared", lambda x: x**2)
    ps("WienerCubed", lambda x: x**3)
    ps("LnMultWiener", ln)
    leaves = [i for i in range(n) if d[i] == 1]
    v["TerminalWiener"] = sum(D[i, j] for i, j in combinations(leaves, 2))
    v["EdgeWiener"] = nx.wiener_index(L) if m else 0
    for q in range(1, 11):
        ps(f"DistanceCount{q}", lambda x: x == q)
    v["Unipolarity"] = sig.min()
    v["Centralization"] = (sig - sig.min()).sum()
    v["DistanceVariation"] = np.ptp(sig)
    v["MeanDistanceDegreeDeviation"] = abs(sig - sig.mean()).mean()
    v["MeanSquareDistance"] = sq((D**2).sum() / np.float64(n * (n - 1)))
    v["ClosenessSum"] = sum(nx.closeness_centrality(G).values()) if n > 1 else None
    v["SumBalaban"] = m / (m - n + 2) * sum(1 / sq(sig[a] + sig[b]) for a, b in E)
    v["SchultzMTI"] = (d @ (A + D)).sum()
    v["DegreeDistance"] = nx.schultz_index(G) if n > 1 else 0
    v["Gutman"] = nx.gutman_index(G) if n > 1 else 0
    v["DegreeHararyAdd"] = sum((d[i] + d[j]) / D[i, j] for i, j in P)
    v["DegreeHararyMul"] = sum(d[i] * d[j] / D[i, j] for i, j in P)
    acc = dict.fromkeys(
        """Szeged RevisedSzeged EdgeSzeged RevisedEdgeSzeged EdgeVertexSzeged WeightedSzegedAdd
        WeightedSzegedMul VertexPI EdgePI Mostar EdgeMostar WeightedMostarAdd WeightedMostarMul
        GA2""".split(), 0.0)
    for a, b in E:
        nu = sum(D[a, x] < D[b, x] for x in range(n))
        nv = sum(D[a, x] > D[b, x] for x in range(n))
        ea = [min(D[a, x], D[a, y]) for x, y in E]
        eb = [min(D[b, x], D[b, y]) for x, y in E]
        mu = sum(x < y for x, y in zip(ea, eb))
        mv = sum(x > y for x, y in zip(ea, eb))
        n0, m0 = n - nu - nv, m - mu - mv
        acc["Szeged"] += nu * nv
        acc["RevisedSzeged"] += (nu + n0 / 2) * (nv + n0 / 2)
        acc["EdgeSzeged"] += mu * mv
        acc["RevisedEdgeSzeged"] += (mu + m0 / 2) * (mv + m0 / 2)
        acc["EdgeVertexSzeged"] += (nu * mv + nv * mu) / 2
        acc["WeightedSzegedAdd"] += (d[a] + d[b]) * nu * nv
        acc["WeightedSzegedMul"] += d[a] * d[b] * nu * nv
        acc["VertexPI"] += nu + nv
        acc["EdgePI"] += mu + mv
        acc["Mostar"] += abs(nu - nv)
        acc["EdgeMostar"] += abs(mu - mv)
        acc["WeightedMostarAdd"] += (d[a] + d[b]) * abs(nu - nv)
        acc["WeightedMostarMul"] += d[a] * d[b] * abs(nu - nv)
        acc["GA2"] += 2 * sq(nu * nv) / (nu + nv)
    v.update(acc)

    # 離心度
    v["TotalEccentricity"] = ecc.sum()
    v["AverageEccentricity"] = ecc.mean()
    v["Eccentric"] = abs(ecc - ecc.mean()).mean()
    v["ConnectiveEccentricity"] = (d / ecc).sum()
    v["EccentricDistanceSum"] = (ecc * sig).sum()
    v["AdjacentEccentricDistanceSum"] = (ecc * sig / d).sum()
    v["EccentricAdjacency"] = (S / ecc).sum()
    M = np.array([np.prod([d[j] for j in G[i]]) for i in range(n)])
    v["AugmentedEccentricConnectivity"] = (M / ecc).sum()
    v["SuperaugmentedEccentricConnectivity"] = (M / ecc**2).sum()
    v["ZagrebEccentricity1"] = (ecc**2).sum()
    es("ZagrebEccentricity2", lambda a, b: a * b, ecc)
    es("GA4", lambda a, b: 2 * sq(a * b) / (a + b), ecc)
    es("ABC5", lambda a, b: sq((a + b - 2) / (a * b)), ecc)
    es("EccentricHarmonic", lambda a, b: 2 / (a + b), ecc)
    es("EccentricRandic", lambda a, b: 1 / sq(a * b), ecc)

    # 抵抗・迂回
    Lap = np.diag(d) - A
    Lp = np.linalg.pinv(Lap)
    R = np.add.outer(np.diag(Lp), np.diag(Lp)) - 2 * Lp
    np.fill_diagonal(R, 0)
    v["Kirchhoff"] = sum(R[i, j] for i, j in P)
    v["DegreeKirchhoffMul"] = sum(d[i] * d[j] * R[i, j] for i, j in P)
    v["DegreeKirchhoffAdd"] = sum((d[i] + d[j]) * R[i, j] for i, j in P)
    v["ResistanceHarary"] = sum(1 / R[i, j] for i, j in P)
    v["GlobalCyclicity"] = sum(1 / R[a, b] - 1 for a, b in E)
    T = longest_path_lengths(G)
    v["HyperDetour"] = sum((T[i, j] + T[i, j] ** 2) / 2 for i, j in P)
    v["DetourHarary"] = sum(1 / T[i, j] for i, j in P)
    v["DistanceDetourQuotient"] = sum(D[i, j] / T[i, j] for i, j in P)

    # 数え上げ
    v["MPC1"] = m
    walk = [np.linalg.matrix_power(A, q) for q in range(6)]
    for q in range(2, 6):
        t = 0.0
        for i in range(n):
            layer = [(i,)]
            for _ in range(q):
                layer = [p + (x,) for p in layer for x in G[p[-1]] if x not in p]
            t += len(layer) / np.float64(walk[q][i].sum())
        v[f"PW{q}"] = t / n
    z, i_sets = matchings(E), independent_sets(G)
    v["HosoyaZ"], v["LnHosoyaZ"] = z, math.log(z)
    v["MerrifieldSimmons"], v["LnMerrifieldSimmons"] = i_sets, math.log(i_sets)
    v["PerfectMatchings"] = perfect_matchings(G)

    # 情報
    dists = [D[i, j] for i, j in P]
    v["MeanDistanceEqualityInfo"] = shannon(counts(dists))
    v["TotalDistanceEqualityInfo"] = len(P) * shannon(counts(dists))
    v["MeanDistanceMagnitudeInfo"] = shannon(dists)
    v["TotalDistanceMagnitudeInfo"] = W * shannon(dists)
    v["VertexDegreeEqualityInfo"] = shannon(counts(d))
    v["VertexDegreeMagnitudeInfo"] = shannon(d)
    v["EdgeDegreeEqualityInfo"] = shannon(counts(tuple(sorted((d[a], d[b]))) for a, b in E))
    v["RadialCentricInfo"] = shannon(counts(ecc))
    v["EccentricityMagnitudeInfo"] = shannon(ecc)
    v["DistanceDegreeEqualityInfo"] = shannon(counts(sig))
    v["DistanceDegreeMagnitudeInfo"] = shannon(sig)
    lg = lambda x: x * math.log2(x) if x > 0 else 0.0
    u = np.array([-sum(lg(x / sig[i]) for x in D[i]) if n > 1 else np.nan for i in range(n)])
    y = np.array([sum(lg(x) for x in D[i]) for i in range(n)])
    f = np.array([lg(x) for x in sig])
    for name, x in (("U", u), ("V", f - u), ("X", f - y), ("Y", y)):
        v["Balaban" + name] = m / (m - n + 2) * sum(np.float64(x[a] * x[b]) ** -0.5 for a, b in E)

    # スペクトル
    w = np.linalg.eigvalsh(A)
    v["Estrada"] = nx.estrada_index(G)
    v["NaturalConnectivity"] = ln(np.exp(w).mean())
    v["SpectralBipartivity"] = np.cosh(w).sum() / np.exp(w).sum()
    v["ResolventEnergy"] = np.trace(np.linalg.inv(n * np.eye(n) - A)) if n > 1 else 1.0
    v["Nullity"] = n - np.linalg.matrix_rank(A, tol=1e-8)
    desc = sorted(w, reverse=True)
    v["GraphHomoLumoGap"] = desc[(n + 1) // 2 - 1] - desc[-(-(n + 1) // 2) - 1]
    lw = np.linalg.eigvalsh(Lap)
    v["LaplacianEnergy"] = abs(lw - k).sum()
    v["LaplacianEnergyLike"] = sq(np.clip(lw, 0, None)).sum() if n > 1 else 0
    v["LaplacianEstrada"] = np.exp(lw - k).sum()
    v["AlgebraicConnectivity"] = lw[1] if n > 1 else None
    v["Mohar2"] = 4 / (n * lw[1]) if n > 1 else None
    trees = np.linalg.det(Lap[1:, 1:]) if n > 1 else 1.0
    v["SpanningTrees"], v["LnSpanningTrees"] = trees, ln(trees)
    Q = np.diag(d) + A
    v["SignlessLaplacianEnergy"] = abs(np.linalg.eigvalsh(Q) - k).sum()
    X = A / sq(np.outer(d, d)) if m else A
    if n > 1:
        # 定常分布 π への平均初到達時間 (基本行列のトレース - 1)
        pi = d / d.sum()
        Z = np.linalg.inv(np.eye(n) - A / d[:, None] + np.outer(np.ones(n), pi))
        v["KemenyConstant"] = np.trace(Z) - 1
    spectrum(v, "L", Lap, G, leading=False)
    spectrum(v, "Q", Q, G, leading=False)
    spectrum(v, "X", X, G)
    spectrum(v, "RD", np.where(D > 0, 1 / np.where(D > 0, D, 1), 0), G)
    spectrum(v, "DDt", np.where(T > 0, D / np.where(T > 0, T, 1), 0), G)
    spectrum(v, "Om", R, G)
    return v


def main():
    calc = mordred_calculator()
    for line in sys.stdin:
        smiles = line.strip()
        if not smiles:
            continue
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print("skip:", smiles, file=sys.stderr)
            continue
        values = {str(k): number(x) for k, x in calc(mol).items()}
        kekule = Chem.AddHs(mol)
        Chem.Kekulize(kekule)
        total = sum(b.GetBondTypeAsDouble() for b in kekule.GetBonds())
        for q in range(6):
            ic = values[f"IC{q}"]
            values[f"BIC{q}"] = number(ic / np.log2(np.float64(total))) if ic is not None else None
        extra = rdkit_values(mol)
        if len(Chem.GetMolFrags(mol)) == 1:
            extra.update(reference_values(mol))
        for key, x in extra.items():
            assert key not in values, key
            values[key] = number(x)
        # 有効 9 桁に丸めてフィクスチャを小さくする
        print(json.dumps({"s": smiles, "v": {q: x if x is None else float(f"{x:.9g}")
                                            for q, x in values.items()}},
                         ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
