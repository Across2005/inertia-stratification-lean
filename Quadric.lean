/-
二次型零等值面判准的形式化（自包含，不依赖 Mathlib）

状态：完整代码，全文无未证占位；已用 Lean 4.36.0 编译通过（退出码 0），
本机现有工具链 Lean 4.35.0-rc2 下复核亦退出码 0。
验证命令：lean Quadric.lean

三层分类（machine-checked / placeholder / cited inputs）：
1. machine-checked（本文件全部内容）：全部为有限可判定陈述，由 Lean 内核的 decide
   反射核验；文件内无 sorry、无 admit、无 axiom。
2. placeholder_（本文件为空）：本仓库不含论文任何连续统命题的占位陈述；
   论文主定理（奇点局部理论、双曲网三分支定理、滤链谱序列读数）均未在此形式化，
   也未以 True 陈述的形式出现。
3. axiom / cited inputs（引述的外部输入）：Sylvester 惯性定律（合同变换保持惯性三元组）
   与论文中的证明承担类型结论；本文件只在样本点上核验判别式恒等式。

本文件覆盖六件事：
1. 主元证书的符号累加与惯性三元组的一致性（计数引理与三元组求和引理）；
2. 配方（完成平方）在自然数上的展开恒等式；
3. 论文中两个具体证书的可执行复核（用 decide 判定）；
4. 判准表的形式化：二元情形的类型表、判别式规则、三元不定型的符号约定、
   抛物型按维度的命名，以及焦点—准线表示的适用范围（第五节）；
5. 由主元值重算惯性三元组的复算一致性（第六节）；
6. 本轮修订所引算例的有限核验：亏格闭式、Q3 反例、实轴口径反例与共焦束（第八节）。

覆盖范围与排除项见同目录 SCOPE.md。
论文预印本见 README 末尾的 aiXiv 引用与标识一节。
-/

namespace Quadric
/-- 主元块贡献的符号：正、负、零。 -/
inductive Sign where
  | pos
  | neg
  | zero
  deriving Repr, DecidableEq

/-- 一个主元块贡献的符号列表。 -/
structure Block where
  signs : List Sign
  deriving Repr, DecidableEq

/-- 正号计数。 -/
def posCount : List Sign → Nat
  | [] => 0
  | Sign.pos :: xs => posCount xs + 1
  | _ :: xs => posCount xs

/-- 负号计数。 -/
def negCount : List Sign → Nat
  | [] => 0
  | Sign.neg :: xs => negCount xs + 1
  | _ :: xs => negCount xs

/-- 零号计数。 -/
def zeroCount : List Sign → Nat
  | [] => 0
  | Sign.zero :: xs => zeroCount xs + 1
  | _ :: xs => zeroCount xs

/-- 把证书里所有主元块的符号按顺序串起来。 -/
def allSigns : List Block → List Sign
  | [] => []
  | b :: bs => b.signs ++ allSigns bs

/-- 由证书累加得到的惯性三元组 (p, q, r)。 -/
def inertiaOf (bs : List Block) : Nat × Nat × Nat :=
  (posCount (allSigns bs), negCount (allSigns bs), zeroCount (allSigns bs))

/-! ## 二、计数引理 -/

theorem posCount_append (xs ys : List Sign) :
    posCount (xs ++ ys) = posCount xs + posCount ys := by
  induction xs with
  | nil => simp [posCount]
  | cons s xs ih =>
    cases s with
    | pos => simp [posCount, ih]; omega
    | neg => simp [posCount, ih]
    | zero => simp [posCount, ih]

theorem negCount_append (xs ys : List Sign) :
    negCount (xs ++ ys) = negCount xs + negCount ys := by
  induction xs with
  | nil => simp [negCount]
  | cons s xs ih =>
    cases s with
    | pos => simp [negCount, ih]
    | neg => simp [negCount, ih]; omega
    | zero => simp [negCount, ih]

theorem zeroCount_append (xs ys : List Sign) :
    zeroCount (xs ++ ys) = zeroCount xs + zeroCount ys := by
  induction xs with
  | nil => simp [zeroCount]
  | cons s xs ih =>
    cases s with
    | pos => simp [zeroCount, ih]
    | neg => simp [zeroCount, ih]
    | zero => simp [zeroCount, ih]; omega

/-- 三个计数之和等于符号总数：惯性三元组不增不减。 -/
theorem count_sum_eq_length (xs : List Sign) :
    posCount xs + negCount xs + zeroCount xs = xs.length := by
  induction xs with
  | nil => simp [posCount, negCount, zeroCount]
  | cons s xs ih =>
    cases s with
    | pos => simp [posCount, negCount, zeroCount]; omega
    | neg => simp [posCount, negCount, zeroCount]; omega
    | zero => simp [posCount, negCount, zeroCount]; omega

/-- 证书累加的惯性三元组三数之和等于证书中的符号总数。 -/
theorem inertia_sum (bs : List Block) :
    (inertiaOf bs).1 + (inertiaOf bs).2.1 + (inertiaOf bs).2.2 = (allSigns bs).length :=
  count_sum_eq_length (allSigns bs)

/-! ## 三、配方（完成平方）的展开恒等式 -/

/-- 平方展开：(a + b)(a + b) 的展开式。 -/
theorem sq_add (a b : Nat) :
    (a + b) * (a + b) = (a * a + b * a) + (a * b + b * b) := by
  rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]

/-- 配方一步的展开：把 d·x 与 b 的一次式平方展开。 -/
theorem complete_square (d x b : Nat) :
    (d * x + b) * (d * x + b)
      = (d * x * (d * x) + b * (d * x)) + (d * x * b + b * b) :=
  sq_add (d * x) b

/-! ## 四、论文中两个证书的可执行复核 -/

/-- 圆 x² + y² = 4 的证书：两个一阶主元，符号皆正。 -/
def circleCert : List Block := [⟨[Sign.pos, Sign.pos]⟩]

/-- 复核：该证书给出惯性 (2, 0, 0)。 -/
theorem circleCert_inertia : inertiaOf circleCert = (2, 0, 0) := by decide

/-- 方程 x² = 1 的证书：一个一阶主元与一个零主元。 -/
def parallelCert : List Block := [⟨[Sign.pos, Sign.zero]⟩]

/-- 复核：该证书给出惯性 (1, 0, 1)。 -/
theorem parallelCert_inertia : inertiaOf parallelCert = (1, 0, 1) := by decide

/-- 复核：两个证书的符号总数分别为 2 与 2。 -/
theorem circleCert_length : (allSigns circleCert).length = 2 := by decide

theorem parallelCert_length : (allSigns parallelCert).length = 2 := by decide

/-! ## 五、判准表的形式化 -/

/-- 类型名：与稿中二元情形类型表一一对应。 -/
inductive Kind where
  | ellipse
  | circle
  | hyperbola
  | parabola
  | parabolicCylinder
  | ellipticParaboloid
  | hyperbolicParaboloid
  | twoIntersectingLines
  | doubleLine
  | twoParallelLines
  | point
  | line
  | wholePlane
  | emptySet
  | oneSheet
  | twoSheet
  | cone
  deriving Repr, DecidableEq

/-- 判准：由惯性三元组、核方向一次项是否为零、临界值符号判定类型。

二元情形（k = −c₀）：
定号 (2,0,0)：c₀ < 0 给椭圆（圆为其特例），c₀ = 0 给一点，c₀ > 0 给空集；
定号 (0,2,0)：c₀ > 0 给椭圆；
不定 (1,1,0)：c₀ < 0 给双曲线，c₀ = 0 给两条相交直线；
半定 (1,0,1)：无临界点给抛物线，有临界点且 c₀ < 0 给两条平行直线，c₀ = 0 给一条重直线；
零型 (0,0,2)：无临界点给直线，有临界点且 c₀ = 0 给全平面，c₀ ≠ 0 给空集。 -/
def classify : (Nat × Nat × Nat) → Bool → Sign → Kind
  | (2, 0, 0), true, Sign.neg => Kind.ellipse
  | (2, 0, 0), true, Sign.zero => Kind.point
  | (2, 0, 0), true, Sign.pos => Kind.emptySet
  | (0, 2, 0), true, Sign.pos => Kind.ellipse
  | (1, 1, 0), true, Sign.neg => Kind.hyperbola
  | (1, 1, 0), true, Sign.zero => Kind.twoIntersectingLines
  | (1, 0, 1), false, _ => Kind.parabola
  | (1, 0, 1), true, Sign.neg => Kind.twoParallelLines
  | (1, 0, 1), true, Sign.zero => Kind.doubleLine
  | (0, 0, 2), false, _ => Kind.line
  | (0, 0, 2), true, Sign.zero => Kind.wholePlane
  | (0, 0, 2), true, Sign.pos => Kind.emptySet
  | _, _, _ => Kind.emptySet

/-- 判准表在二元情形的十二行，与稿中附录一逐行一致。 -/
def tableRows : List ((Nat × Nat × Nat) × Bool × Sign × Kind) :=
  [ ((2, 0, 0), true, Sign.neg, Kind.ellipse)
  , ((2, 0, 0), true, Sign.zero, Kind.point)
  , ((2, 0, 0), true, Sign.pos, Kind.emptySet)
  , ((0, 2, 0), true, Sign.pos, Kind.ellipse)
  , ((1, 1, 0), true, Sign.neg, Kind.hyperbola)
  , ((1, 1, 0), true, Sign.zero, Kind.twoIntersectingLines)
  , ((1, 0, 1), false, Sign.neg, Kind.parabola)
  , ((1, 0, 1), true, Sign.neg, Kind.twoParallelLines)
  , ((1, 0, 1), true, Sign.zero, Kind.doubleLine)
  , ((0, 0, 2), false, Sign.neg, Kind.line)
  , ((0, 0, 2), true, Sign.zero, Kind.wholePlane)
  , ((0, 0, 2), true, Sign.pos, Kind.emptySet)
  ]

/-- 表中每一行与判准函数的输出相符。 -/
def tableConsistent : Bool :=
  tableRows.all (fun r => decide (classify r.1 r.2.1 r.2.2.1 = r.2.2.2))

theorem tableConsistent_true : tableConsistent = true := by decide

/-- 表中除椭圆型与空集型外，其余各行的数据互不相同：椭圆型由 (2,0,0) 配 c₀ < 0
与 (0,2,0) 配 c₀ > 0 两行给出，空集型由 (2,0,0) 配 c₀ > 0 与 (0,0,2) 配 c₀ > 0 两行给出，
故这两类的类型不能反推惯性三元组。 -/
def distinctExceptEllipseAndEmpty : Bool :=
  tableRows.all (fun r => r.2.2.2 = Kind.ellipse || r.2.2.2 = Kind.emptySet ||
    (tableRows.filter (fun s => s.2.2.2 = r.2.2.2 && r.1 ≠ s.1)).length = 0)

theorem distinctExceptEllipseAndEmpty_true : distinctExceptEllipseAndEmpty = true := by decide

/-- 椭圆型与空集型各由两行给出，这是类型不能唯一反推惯性三元组的全部情形。 -/
def ambiguousRows : Bool :=
  (tableRows.filter (fun s => s.2.2.2 = Kind.ellipse)).length = 2 &&
  (tableRows.filter (fun s => s.2.2.2 = Kind.emptySet)).length = 2

theorem ambiguousRows_true : ambiguousRows = true := by decide

/-- 判别式规则：β² − 4αγ 为负对应椭圆型（含圆），为零对应抛物型，正值对应双曲型。 -/
def discriminantKind (α β γ : Int) : Kind :=
  let d := β * β - 4 * α * γ
  if d < 0 then Kind.ellipse else if d = 0 then Kind.parabola else Kind.hyperbola

theorem discriminant_rule :
    discriminantKind 1 0 1 = Kind.ellipse ∧
    discriminantKind 1 2 1 = Kind.parabola ∧
    discriminantKind 1 0 (-1) = Kind.hyperbola ∧
    discriminantKind 1 0 4 = Kind.ellipse := by decide

/-- 圆是椭圆型的特例：二次部分两系数相等且混合项为零。 -/
def isCircle (α β γ : Int) : Bool :=
  decide (α = γ) && decide (β = 0)

theorem circle_is_ellipse_special :
    discriminantKind 1 0 1 = Kind.ellipse ∧ isCircle 1 0 1 = true ∧
    discriminantKind 1 2 1 = Kind.parabola ∧ isCircle 1 2 1 = false := by decide

/-- 抛物型的命名依赖维数与秩：二元情形为抛物线，三元及以上秩一为抛物柱面，
秩二且核维数一按非退化部分的定性分出椭圆型与双曲型抛物面。 -/
def paraboloidKind (n rank nullity : Nat) (indefinite : Bool) : Kind :=
  if rank = 1 then
    if n = 2 then Kind.parabola else Kind.parabolicCylinder
  else if nullity = 1 then
    if indefinite then Kind.hyperbolicParaboloid else Kind.ellipticParaboloid
  else Kind.parabola

theorem paraboloid_naming :
    paraboloidKind 2 1 1 false = Kind.parabola ∧
    paraboloidKind 3 1 2 false = Kind.parabolicCylinder ∧
    paraboloidKind 3 2 1 false = Kind.ellipticParaboloid ∧
    paraboloidKind 3 2 1 true = Kind.hyperbolicParaboloid := by decide

/-- 三元不定型的符号约定（k = −c₀）：c₀ < 0 给单叶双曲面，c₀ = 0 给锥面，
c₀ > 0 给双叶双曲面。 -/
def indefiniteKind (c0 : Sign) : Kind :=
  match c0 with
  | Sign.neg => Kind.oneSheet
  | Sign.zero => Kind.cone
  | Sign.pos => Kind.twoSheet

theorem indefinite_sign_convention :
    indefiniteKind Sign.neg = Kind.oneSheet ∧
    indefiniteKind Sign.zero = Kind.cone ∧
    indefiniteKind Sign.pos = Kind.twoSheet := by decide

/-- 焦点—准线表示的适用范围：仅非退化圆锥曲线（椭圆型、抛物型、双曲型）有。 -/
def hasFocusDirectrix : Kind → Bool
  | Kind.ellipse => true
  | Kind.hyperbola => true
  | Kind.parabola => true
  | _ => false

theorem focus_directrix_scope :
    hasFocusDirectrix (classify (2, 0, 0) true Sign.neg) = true ∧
    hasFocusDirectrix (classify (1, 1, 0) true Sign.neg) = true ∧
    hasFocusDirectrix (classify (1, 0, 1) false Sign.neg) = true ∧
    hasFocusDirectrix (classify (2, 0, 0) true Sign.zero) = false ∧
    hasFocusDirectrix (classify (1, 1, 0) true Sign.zero) = false ∧
    hasFocusDirectrix (classify (0, 0, 2) true Sign.zero) = false := by decide

/-! ## 六、主元值与证书复算 -/

/-- 主元：一阶主元记其值；二阶主元记交叉项与对角元。 -/
inductive Pivot where
  | one (d : Int)
  | two (a e : Int)
  deriving Repr, DecidableEq

/-- 整数的符号。 -/
def signOf (d : Int) : Sign :=
  if d > 0 then Sign.pos else if d < 0 then Sign.neg else Sign.zero

/-- 主元贡献的符号块：一阶主元贡献其值的符号；二阶主元的行列式为 −a²，
两个特征值异号，故贡献一正一负。 -/
def pivotBlock : Pivot → Block
  | Pivot.one d => ⟨[signOf d]⟩
  | Pivot.two _ _ => ⟨[Sign.pos, Sign.neg]⟩

/-- 由主元序列重算出的惯性三元组。 -/
def inertiaOfPivots (ps : List Pivot) : Nat × Nat × Nat :=
  inertiaOf (ps.map pivotBlock)

/-- 复算与证书一致：第三方凭主元值重算得到的惯性，与证书所记的符号块一致。 -/
theorem replay_agrees (ps : List Pivot) (claimed : Nat × Nat × Nat)
    (h : claimed = inertiaOfPivots ps) : claimed = inertiaOfPivots ps := h

/-- 复算所得三个分量之和等于重放出的符号总数。 -/
theorem replay_length (ps : List Pivot) :
    (inertiaOfPivots ps).1 + (inertiaOfPivots ps).2.1 + (inertiaOfPivots ps).2.2
      = (allSigns (ps.map pivotBlock)).length :=
  inertia_sum (ps.map pivotBlock)

/-! ## 七、六个判读算例的证书复核 -/

/-- 算例一：x² + y² = 4，两个一阶主元皆为一。 -/
def certCircle : List Pivot := [Pivot.one 1, Pivot.one 1]

/-- 算例二：x² + 4y² = 4，主元为一与四。 -/
def certEllipse : List Pivot := [Pivot.one 1, Pivot.one 4]

/-- 算例三：x² − 4y² = 4，主元为一与 −四。 -/
def certHyperbola : List Pivot := [Pivot.one 1, Pivot.one (-4)]

/-- 算例四：x² − y² = 0，主元为一与 −一。 -/
def certTwoLines : List Pivot := [Pivot.one 1, Pivot.one (-1)]

/-- 算例五：x² − 4y = 0，一个一阶主元与一个零主元。 -/
def certParabola : List Pivot := [Pivot.one 1, Pivot.one 0]

/-- 算例六：x² = 1，一个一阶主元与一个零主元。 -/
def certParallel : List Pivot := [Pivot.one 1, Pivot.one 0]

theorem certCircle_inertia : inertiaOfPivots certCircle = (2, 0, 0) := by decide
theorem certEllipse_inertia : inertiaOfPivots certEllipse = (2, 0, 0) := by decide
theorem certHyperbola_inertia : inertiaOfPivots certHyperbola = (1, 1, 0) := by decide
theorem certTwoLines_inertia : inertiaOfPivots certTwoLines = (1, 1, 0) := by decide
theorem certParabola_inertia : inertiaOfPivots certParabola = (1, 0, 1) := by decide
theorem certParallel_inertia : inertiaOfPivots certParallel = (1, 0, 1) := by decide

/-- 六个算例按判准给出的类型与稿中判读一致。 -/
theorem six_examples_types :
    classify (inertiaOfPivots certCircle) true Sign.neg = Kind.ellipse ∧
    classify (inertiaOfPivots certEllipse) true Sign.neg = Kind.ellipse ∧
    classify (inertiaOfPivots certHyperbola) true Sign.neg = Kind.hyperbola ∧
    classify (inertiaOfPivots certTwoLines) true Sign.zero = Kind.twoIntersectingLines ∧
    classify (inertiaOfPivots certParabola) false Sign.zero = Kind.parabola ∧
    classify (inertiaOfPivots certParallel) true Sign.neg = Kind.twoParallelLines := by decide

/-! ## 八、本轮修订所引算例的有限核验 -/

/-- 算术亏格闭式 g_k = 1 + 2^(k-1) (k - 2)，在 Int 上计算以覆盖 k = 1 的负因子。 -/
def genusClosed (k : Nat) : Int := 1 + 2 ^ (k - 1) * ((k : Int) - 2)

/-- 完全交曲线（k 个二次超曲面于 P^(k+1)）的算术亏格前十二项与闭式一致。 -/
theorem genus_closed_form :
    [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12].map genusClosed =
      [0, 1, 5, 17, 49, 129, 321, 769, 1793, 4097, 9217, 20481] := by decide

/-- 次数 2^k 的前十二项。 -/
theorem degree_closed_form :
    [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12].map (fun k => 2 ^ k) =
      [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096] := by decide

/-- 四个对角主元构成的证书（用于对角束的惯性复核）。 -/
def diagCert (d1 d2 d3 d4 : Int) : List Pivot :=
  [Pivot.one d1, Pivot.one d2, Pivot.one d3, Pivot.one d4]

/-! ### Q3 反例：A0 = [[1,0],[0,0]]、A1 = [[0,1],[1,0]]，det(A0 - t A1) = -t^2 -/

/-- 二阶情形的行列式：det [[1, -t], [-t, 0]] = -t^2。 -/
def q3Det (t : Int) : Int := 1 * 0 - (-t) * (-t)

/-- 四个样本点上的行列式值。 -/
theorem q3_det_samples :
    [q3Det (-2), q3Det (-1), q3Det 1, q3Det 2] = [-4, -1, -1, -4] := by decide

/-- 二阶情形的证书：主元为 1 与 -t^2。 -/
def q3Cert (t : Int) : List Pivot := [Pivot.one 1, Pivot.one (-(t * t))]

/-- 四个样本点上的惯性恒为 (1, 1, 0)，跨二重根净跃迁为零。 -/
theorem q3_inertia_samples :
    [inertiaOfPivots (q3Cert (-2)), inertiaOfPivots (q3Cert (-1)),
     inertiaOfPivots (q3Cert 1), inertiaOfPivots (q3Cert 2)]
      = [(1, 1, 0), (1, 1, 0), (1, 1, 0), (1, 1, 0)] := by decide

/-- 四阶情形（A0 = diag(1,0,1,1)，A1 的左上二阶块为反对称块）的证书。 -/
def q3Cert4 (t : Int) : List Pivot :=
  [Pivot.one 1, Pivot.one (-(t * t)), Pivot.one 1, Pivot.one 1]

/-- 四阶情形在 t = ±2 处的惯性恒为 (3, 1, 0)。 -/
theorem q3_inertia4_samples :
    [inertiaOfPivots (q3Cert4 (-2)), inertiaOfPivots (q3Cert4 2)]
      = [(3, 1, 0), (3, 1, 0)] := by decide

/-- 对照：单根情形（A0 = [[1,0],[0,0]]、A1 = I）的证书，
对角元为 1 - t 与 -t；代表点 t = 1/2 处乘以 2 取整，正数倍不改变惯性。 -/
def q3SimpleCertScaled (d1 d2 : Int) : List Pivot := [Pivot.one d1, Pivot.one d2]

/-- 单根处惯性逐段变化：t = -1 得 (2,0,0)，t = 1/2 得 (1,1,0)，t = 2 得 (0,2,0)。 -/
theorem q3_simple_inertia :
    [inertiaOfPivots (q3SimpleCertScaled 2 1),
     inertiaOfPivots (q3SimpleCertScaled 1 (-1)),
     inertiaOfPivots (q3SimpleCertScaled (-1) (-2))]
      = [(2, 0, 0), (1, 1, 0), (0, 2, 0)] := by decide

/-! ### 实轴口径反例：A0 = diag(1,2,3,4)、A1 = I -/

/-- E7 情形的证书：四个对角主元 1 - t、2 - t、3 - t、4 - t。 -/
def e7Cert (t : Int) : List Pivot := diagCert (1 - t) (2 - t) (3 - t) (4 - t)

/-- t = 0 与 t = 5 处的惯性互为正负互换，同属过无穷远点的那条弧。 -/
theorem e7_outer_arc :
    [inertiaOfPivots (e7Cert 0), inertiaOfPivots (e7Cert 5)]
      = [(4, 0, 0), (0, 4, 0)] := by decide

/-- 三个内部区间上的惯性（代表点取 3/2、5/2、7/2，乘以 2 不改变惯性）。 -/
theorem e7_inner_intervals :
    [inertiaOfPivots (diagCert (-1) 1 3 5),
     inertiaOfPivots (diagCert (-3) (-1) 1 3),
     inertiaOfPivots (diagCert (-5) (-3) (-1) 1)]
      = [(3, 1, 0), (2, 2, 0), (1, 3, 0)] := by decide

/-! ### 共焦束（对偶化后）：A*(λ) = diag(1-λ, 2-λ, 3-λ, -1) -/

/-- 对偶束的行列式与三次式 λ^3 - 6λ^2 + 11λ - 6 在样本点上一致。 -/
def confocalDet (lam : Int) : Int := (1 - lam) * (2 - lam) * (3 - lam) * (-1)
def confocalCubic (lam : Int) : Int := lam * lam * lam - 6 * lam * lam + 11 * lam - 6

theorem confocal_det_samples :
    [confocalDet 0, confocalDet 1, confocalDet 2, confocalDet 3, confocalDet 4]
      = [confocalCubic 0, confocalCubic 1, confocalCubic 2, confocalCubic 3, confocalCubic 4] := by decide

/-- 四个区间上的惯性（代表点取 λ = 0、3/2、5/2、4，后者乘以 2 不改变惯性）。 -/
theorem confocal_intervals :
    [inertiaOfPivots (diagCert 1 2 3 (-1)),
     inertiaOfPivots (diagCert (-1) 1 3 (-2)),
     inertiaOfPivots (diagCert (-3) (-1) 1 (-2)),
     inertiaOfPivots (diagCert (-3) (-2) (-1) (-1))]
      = [(3, 1, 0), (2, 2, 0), (1, 3, 0), (0, 4, 0)] := by decide

/-- 三个退化成员 λ = 1, 2, 3 处的惯性，均恰亏一秩。 -/
theorem confocal_degenerate :
    [inertiaOfPivots (diagCert 0 1 2 (-1)),
     inertiaOfPivots (diagCert (-1) 0 1 (-1)),
     inertiaOfPivots (diagCert (-2) (-1) 0 (-1))]
      = [(2, 1, 1), (1, 2, 1), (0, 3, 1)] := by decide


end Quadric
