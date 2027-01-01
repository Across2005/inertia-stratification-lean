r"""惯性滤链与谱序列的可复算（双曲情形）：由惯性数据预测底点集实点数。

背景。文献 [Degtyarev–Itenberg–Kharlamov, arXiv:0806.4077] 4.1 节对实
维度 r 的二次型线性系统 x ↦ q_x（作用于 P^N）构造
    L+ = {(x, u) ∈ S^r × P^N_R : q_x(u) > 0}，
并证明 L+ 同伦等价于 P^N_R \ V_R（V 为底点集，Lemma 4.1.1）；
命题 4.1.2 给出 b0(L+) = b1(L+) = 1，且 V_R 非奇异时 b2(L+) = b0(V_R) + 1；
定理 4.1.4 给出谱序列
    E^2_{pq} = H_p(Ω_{N-q})  ==>  H_{p+q}(L+),
其中 Ω_i = {x ∈ S^r : ind x <= i}，ind 为负惯性指数，Ω_i 为闭集。

本文代入 N = 3（四阶对称矩阵）、r = 2（网），S^2 为参数球面。
双曲情形下 S^2 \ C̃（判别式曲线的提升）恰有五个连通分支，由定理 4.3(iv)
其负惯性指数依次为 0, 1, 2, 3, 4，且分支排成链
    D+ — A+ — M̃ — A− — D− .

本模块完成三件事。
(A) 由分支的惯性指数与链结构定出 Ω_i（i = -1..4）的同调（系数 Z/2）。
(B) 由 E^2_{pq} = H_p(Ω_{3-q}) 出发跑完谱序列，得 H_*(L+)。
(C) 两项独立核验：
    (C1) b2(L+) 与由底点集实点数直接算出的 b0(V_R) + 1 比对；
    (C2) V_R 为空时 L+ 同伦等价于 RP^3，故 H_*(L+) 应等于 H_*(RP^3; Z/2)。

全部同调以 Z/2 为系数，故 Betti 数即维数。
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hyperbolic_net as hn  # noqa: E402

N_DIM = 3          # 二次型作用于 P^3
R_DIM = 2          # 网：参数空间维数 r = 2，球面 S^2
MAXQ = N_DIM + 1   # q 的取值范围 0..N+1


# ---------------------------------------------------------------- 区域模型
# 双曲情形下 S^2 \ C̃ 的五个连通分支。链结构由二重覆盖决定：
#   RP^2 的内区域是圆盘，其逆像为两个圆盘；
#   中环带是圆盘内的环带，覆盖平凡，其逆像为两个环带；
#   外区域是 Möbius 带，其二重覆盖为一个环带。
# 因此分支排成 D+ — A+ — M̃ — A− — D−，四个边界圆 c1..c4 依次为
#   c1 = ∂D+ = A+ 的一侧，c2 = A+ 的另一侧 = M̃ 的一侧，
#   c3 = M̃ 的另一侧 = A− 的一侧，c4 = A− 的另一侧 = ∂D−。
REGIONS = [
    {"name": "D+", "kind": "disk", "chi": 1, "ind": 0, "boundary": ["c1"]},
    {"name": "A+", "kind": "annulus", "chi": 0, "ind": 1, "boundary": ["c1", "c2"]},
    {"name": "M~", "kind": "annulus", "chi": 0, "ind": 2, "boundary": ["c2", "c3"]},
    {"name": "A-", "kind": "annulus", "chi": 0, "ind": 3, "boundary": ["c3", "c4"]},
    {"name": "D-", "kind": "disk", "chi": 1, "ind": 4, "boundary": ["c4"]},
]

# 边界圆上的负惯性指数。由 ind 的下半连续性，边界点处的 ind 不超过
# 相邻两个分支的 ind 之最小者；亏秩一处的 ind 恰取到该最小者。
CIRCLES = {
    "c1": min(0, 1),
    "c2": min(1, 2),
    "c3": min(2, 3),
    "c4": min(3, 4),
}


def check_model():
    """核验区域模型的内部一致性。"""
    # 每个边界圆恰被两个分支共享
    for c in CIRCLES:
        owners = [r["name"] for r in REGIONS if c in r["boundary"]]
        assert len(owners) == 2, (c, owners)
    # 欧拉示性数之和为 χ(S^2) = 2（圆对 χ 的贡献为零）
    total = sum(r["chi"] for r in REGIONS)
    assert total == 2, total
    # 分支的 ind 两两不同且恰为 0..4
    inds = sorted(r["ind"] for r in REGIONS)
    assert inds == [0, 1, 2, 3, 4], inds
    # 链结构：相邻分支共享且只共享一个边界圆
    for i in range(len(REGIONS) - 1):
        shared = set(REGIONS[i]["boundary"]) & set(REGIONS[i + 1]["boundary"])
        assert len(shared) == 1, (i, shared)
    return True


# ---------------------------------------------------------------- 同调
def surface_betti(chi, k, orientable=True):
    """连通紧致曲面的 Z/2-Betti 数。

    k 为边界分支数，chi 为欧拉示性数。
    k >= 1 时 b0 = 1, b1 = 1 - chi, b2 = 0（与可定向性无关）。
    k = 0 时 b2 = 1（可定向）或 0（不可定向），b1 = 2 - chi。
    """
    if k >= 1:
        return {"b0": 1, "b1": 1 - chi, "b2": 0}
    if orientable:
        return {"b0": 1, "b1": 2 - chi, "b2": 1}
    return {"b0": 1, "b1": 2 - chi, "b2": 0}


def omega(i):
    """Ω_i = {x ∈ S^2 : ind x <= i} 的同调。"""
    if i < 0:
        return {"index": i, "regions": [], "circles": [], "boundary": [],
                "chi": 0, "k": 0,
                "betti": {"b0": 0, "b1": 0, "b2": 0}}
    regions = [r for r in REGIONS if r["ind"] <= i]
    circles = [c for c, v in CIRCLES.items() if v <= i]
    chi = sum(r["chi"] for r in regions)
    # Ω_i 的边界 = 属于 Ω_i 且与某个不属于 Ω_i 的分支相邻的圆
    inc = set(regions_name for regions_name in [r["name"] for r in regions])
    boundary = []
    for c in circles:
        owners = [r["name"] for r in REGIONS if c in r["boundary"]]
        if any(o not in inc for o in owners):
            boundary.append(c)
    k = len(boundary)
    # 连通性：Ω_i 由链上 ind <= i 的分支依次相连而成
    connected = bool(regions)
    betti = surface_betti(chi, k) if connected else {"b0": 0, "b1": 0, "b2": 0}
    return {"index": i, "regions": [r["name"] for r in regions],
            "circles": circles, "boundary": boundary,
            "chi": chi, "k": k, "betti": betti}


def spectral_sequence():
    """E^2_{pq} = H_p(Ω_{N-q}) ==> H_{p+q}(L+)，系数 Z/2。"""
    om = {i: omega(i) for i in range(-1, MAXQ + 1)}
    E2 = {}
    for q in range(0, MAXQ + 1):
        idx = N_DIM - q
        b = om[idx]["betti"] if idx in om else {"b0": 0, "b1": 0, "b2": 0}
        for p in range(0, 3):
            E2[(p, q)] = b.get("b%d" % p, 0)
    # 微分 d_r: E^r_{p,q} -> E^r_{p-r, q+r-1}，r >= 2。
    # 本页只有 p = 0 一列非零，故所有微分平凡。
    nonzero_p = sorted({p for (p, q), v in E2.items() if v})
    differentials_vanish = nonzero_p == [0]
    # E^inf = E^2
    total = {}
    for (p, q), v in E2.items():
        n = p + q
        total[n] = total.get(n, 0) + v
    return {"omega": om, "E2": E2, "differentials_vanish": differentials_vanish,
            "betti_Lplus": {n: total.get(n, 0) for n in range(0, 2 * N_DIM + 2)}}


def main():
    assert check_model()

    # 实算：网与底点集
    R = sp.Matrix([[1, 1, 0, 0],
                   [1, 2, 1, 0],
                   [0, 1, 3, 1],
                   [0, 0, 1, 4]])
    net = hn.analyse(R)
    real_points = (len(net["octad_real_solutions"])
                   + len(net["octad_real_solutions_at_infinity"]))
    total_points = net["octad_total_point_count"]

    # 核验：五个分支的负惯性指数 0..4 在该网上全部出现
    seen = set()
    for row in net["line_intervals"]:
        p, m, r = row["inertia"]
        assert r == 0
        seen.add(m)
    for l in net["lines_through_I"]:
        for row in l["rows"]:
            seen.add(row["inertia"][1])
    assert seen == {0, 1, 2, 3, 4}, seen

    ss = spectral_sequence()
    b = ss["betti_Lplus"]

    # (C1) b2(L+) = b0(V_R) + 1, used only in the empty-base-locus case V_R = ∅
    assert real_points == 0, real_points
    check1 = {"b2_Lplus": b.get(2, 0), "b0_VR": real_points,
              "b0_VR_plus_1": real_points + 1,
              "match": b.get(2, 0) == real_points + 1}
    assert check1["match"], check1

    # (C2) V_R 为空时 L+ ≃ RP^3，H_*(RP^3; Z/2) = Z/2 于 0..3 次
    rp3 = {0: 1, 1: 1, 2: 1, 3: 1, 4: 0}
    check2 = {"betti_Lplus": b, "betti_RP3": rp3,
              "match": all(b.get(n, 0) == rp3[n] for n in rp3)}
    assert check2["match"], (b, rp3)

    res = {
        "setting": "N = 3（四阶对称矩阵），r = 2（网），参数球面 S^2",
        "regions": REGIONS,
        "circle_ind": CIRCLES,
        "omega": {str(i): {"regions": v["regions"], "circles": v["circles"],
                           "boundary": v["boundary"], "chi": v["chi"],
                           "k": v["k"], "betti": v["betti"]}
                  for i, v in ss["omega"].items()},
        "E2_page": {"p%d_q%d" % k: v for k, v in sorted(ss["E2"].items()) if v},
        "differentials_vanish": ss["differentials_vanish"],
        "betti_Lplus": b,
        "octad": {"total_points": total_points, "real_points": real_points},
        "check_b2_vs_b0VR": check1,
        "check_betti_vs_RP3": check2,
    }
    (Path(__file__).resolve().parent.parent / "results" / "spectral_sequence.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")

    print("区域模型核验通过：链 D+ — A+ — M~ — A- — D-，χ 之和 = 2")
    print("Ω_i 的同调：")
    for i in range(-1, MAXQ + 1):
        v = ss["omega"][i]
        print("  Ω_%2d  分支 %-18s 边界 %-10s χ=%d k=%d  b=(%d,%d,%d)" % (
            i, ",".join(v["regions"]) or "空", ",".join(v["boundary"]) or "空",
            v["chi"], v["k"], v["betti"]["b0"], v["betti"]["b1"], v["betti"]["b2"]))
    print("E^2 页非零项：", {("p%d,q%d" % k): v
                          for k, v in sorted(ss["E2"].items()) if v})
    print("所有微分平凡：", ss["differentials_vanish"])
    print("H_*(L+; Z/2) 的 Betti 数：", b)
    print("核验 (C1)：b2(L+) = %d，b0(V_R) + 1 = %d，一致：%s" % (
        check1["b2_Lplus"], check1["b0_VR_plus_1"], check1["match"]))
    print("核验 (C2)：H_*(L+) 与 H_*(RP^3; Z/2) 一致：%s" % check2["match"])
    print("底点集：%d 个点，其中实点 %d 个" % (total_points, real_points))


if __name__ == "__main__":
    main()
