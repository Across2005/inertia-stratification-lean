# 二次型、束与网的惯性分层 —— Lean 形式化

# Inertia Stratification of Quadratic Forms, Pencils and Nets — Lean Formalization

本仓库收录论文《二次型、束与网的惯性分层及奇点局部理论》
（*Inertia Stratification of Quadratic Forms, Pencils and Nets with a Local Theory at Singularities*，
英文稿题名 *From a Single Quadratic Form to Pencils and Nets of Quadratic Forms: Inertia Stratification,
Local Theory at Singularities, and the Three-Region Theorem*）配套的形式化代码与核验脚本。

**论文预印本 / Preprint：<https://aixiv.online/abs/2701.00087>**

其中经过 Lean 机器验证的部分为 **Quadric.lean**，
自包含、不依赖 Mathlib、无 `sorry`、无 `admit`、无 `axiom`，在 Lean 4.36.0 下编译退出码 0、零错误零警告。

## 验证状态

- 工具链：Lean 4.36.0（commit 611c117b，Release），Lake 5.0.0；本机现有的 Lean 4.35.0-rc2 下亦复核通过（退出码 0）。
- 复现：在本目录执行 `lean Quadric.lean`，无输出即通过。
- 核验方式：全部为有限可判定陈述，由 Lean 内核的 `decide` 反射核验。

## 已形式化的内容（machine-checked）

1. 主元证书的符号累加与惯性三元组的一致性（计数引理、三元组求和引理）。
2. 配方（完成平方）在自然数上的展开恒等式。
3. 两个具体证书的可执行复核。
4. 判准表的形式化：二元类型表、表与判准的一致性、类型对惯性的唯一性与歧义情形、判别式规则、圆为椭圆特例、抛物型按维度的命名、三元不定型的符号约定、焦点—准线表示的适用范围。
5. 由主元值重算惯性的复算一致性。
6. 六个判读算例的证书复核。
7. 修订所引算例的有限核验：算术亏格闭式前十二项、Q3 反例族、实轴口径反例、共焦束对偶化后的行列式与惯性。

详细的覆盖范围与排除项见 `SCOPE.md`。

## 未形式化的内容（placeholder 层为空）

- 论文连续层面的主定理（定理 6.1 局部首项与切锥、定理 6.3 穿越跃迁、定理 7.3 双曲网三区域定理及第 8 节谱序列定理）依赖特征值连续性与实代数几何，未在 Lean 文件中形式化，也未声称经机器证明。
- 「合同变换保持惯性」由 Sylvester 惯性定律承担，该定律未在此形式化；证书重放只核验「按主元序列累加出的符号计数等于所记惯性三元组」，不直接推出类型结论。
- 多项式环上的一般恒等式只在样本点上核验，一般结论由论文证明承担。

本仓库不含论文任何连续统命题的机器证明，也不用 `True` 陈述的形式充当连续统命题的占位证明；
上面的主定理既没有被形式化，也没有被以任何形式断言为已验证。任何引用应据此表述。

## 引述的输入（cited inputs）

- Sylvester 惯性定律：合同变换保持惯性三元组，由论文承担。
- 论文中的证明：奇点处的穿越跃迁公式、亏秩二与亏秩三的局部型、双曲网的三分支定理、惯性滤链与谱序列读数，全部由论文的证明承担，不由本仓库承担。

## 数值核验脚本（verify/）

论文中「已核验」的每一个数值结论都由随仓库存放的脚本重新计算：

- `verify/run_verification.py`：从仓库根目录运行，退出码 0 表示全部通过；所存输出为 `verify/run_verification.out`。
- `verify/modules/`：精确有理算术模块（合同消去与证书复算、八个横截路径表与细化隔离区间、穿越跃迁与表 5 全部 16 种组合及配对穷尽性、扇区跃迁与奇异 $M_2$ 修订构型、亏秩三切锥、(2,2) 束算例、双曲网、滤链与谱序列、一般网实型判定，以及清单 D.5 对应的 `singularity_local.py` 和其 22 项单元测试）。
- 附录 D 的清单 D.1–D.5 为完整核心模块（D.3、D.4 位于 `verify/modules/quadric_classify/`），清单 D.6–D.9 在论文中标为节选，未删节模块全部在 `verify/modules/` 中并由 `run_verification.py` 统一运行。
- `verify/results/`：各模块写出的 JSON 结果。
- `verify/README.md`：脚本与论文各节、各表之间的对应关系。

复现要求：Python 3.14 与 sympy 1.14（另需 numpy 2.5，scipy 用于特征值一侧的对照核验）。

## 未纳入本仓库的文件

- `Inertia.lean`：早期依赖 Mathlib 的草案，含 `sorry` 占位，已由 Quadric.lean 取代，未通过验证，故不收录。
- 论文中的数值结论由独立的精确有理算术计算包与主元证书复算承担，计算层现随仓库存放在 `verify/`。

## 许可

Apache License 2.0，见 `LICENSE`。

## 作者

郑越（Yue Zheng），中国民航大学。ORCID: 0009-0001-6730-0935。

## Citation and identifier

- Paper page (aiXiv): <https://aixiv.online/abs/2701.00087>
- PDF of the deposited version: <https://aixiv.online/pdf/2701.00087v6>
- LaTeX source of the deposited version: <https://aixiv.online/src/2701.00087v6>
- BibTeX: <https://aixiv.online/bibtex/2701.00087>
- Deposited version: v6; content hash of the deposited LaTeX source: `sha256:a15a7204498024908718d486853e0e2c3373ada9d1679fb9678f14fdcd11aea6`（与 v5 字节相同）
- Earlier deposited version: v5, `sha256:a15a7204498024908718d486853e0e2c3373ada9d1679fb9678f14fdcd11aea6` (2027-01-02T02:12:38Z)
- Earlier deposited version: v4, `sha256:19ab6f4cc5da59508bc127302c9186c354fdbd64394e813221a4ac9dfcf01ba8` (2027-01-01T17:13:11Z)
- Earlier deposited version: v3, `sha256:1cb22d5754bf297511cf670a8916256388ffa18c464726cf2fd776f9f23ec193` (2027-01-01T16:23:03Z)
- Earlier deposited version: v2, `sha256:3958ce02b8cf7134e39df8ddb71e1daa885ab38ced49f3c37617bd386e35a3a7` (2027-01-01T08:51:45Z)
- Earlier deposited version: v1, `sha256:4a32d02a6ea017d424f479f9a595d803d6a4fa16eb2b7a0f9726dd27e5e7fe8b` (2027-01-01T08:25:24Z)
- Primary category: math.AG

aiXiv 提供的 BibTeX 原文：

```bibtex
@misc{zheng2027aixiv270100087,
  title         = {From a Single Quadratic Form to Pencils and Nets of Quadratic Forms: Inertia Stratification, Local Theory at Singularities, and the Three-Region Theorem},
  author        = {Yue Zheng},
  year          = {2027},
  eprint        = {2701.00087},
  archivePrefix = {aiXiv},
  primaryClass  = {math.AG},
  url           = {https://aixiv.online/abs/2701.00087},
  note          = {aiXiv:2701.00087v4, sha256:19ab6f4cc5da5950…. Code: https://github.com/Across2005/inertia-stratification-lean}
}
```

说明：aiXiv 记录目前不暴露 DOI 字段，标识即 aiXiv 号 `2701.00087`；版本哈希是所存 LaTeX 字节的不可变凭据，
其覆盖范围为所存源码字节（`hash_covers: latex-source-bytes`），v5 的提交时刻为 2027-01-02T02:12:38Z。本仓库不编造 DOI。

修订沿革：v2 修正了 v1 审读提出的扇区惯性公式、奇异 Schur 补项断言、射影型判定、摘要中缺少假设的陈述、
第八节关于实分支数的结论与六条著录错误；v3 补上了上轮遗留的附录 C.2 断言、表 5 的 (2,1) 行、光滑性证书的
图卡表述与硬编码编号引用；v5 修正了 v4 审读提出的两处 soundness（命题 6.8 的 $t^{j}$ 重复计数与下一层递推应为
束 $(-M_2,N)$、定理 6.2(ii) 在 $j=3$ 时的幅度为 $\{1,3\}$）与三条备注（光滑性证书改为去齐次化的三个图卡、
补引 Robbin--Salamon 与 Giambò--Piccione--Portaluri 并改写表 10 的 Q6/Q7 判决、第十节小节数与定理 3.2 的措辞）。
两份新增构型（$j=3$ 的扇区跃迁与命题 6.8 的递推层）已写入论文，并由 `verify/run_verification.py` 复算。
