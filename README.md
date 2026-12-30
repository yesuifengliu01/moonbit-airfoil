# MoonBit Airfoil

纯 MoonBit 实现的亚声速翼型面元法、黏性边界层（Drela $e^N$ / Michel / 尾流积分）、多段高升力翼型、镜像法地面效应、Kulfan CST 与 Levenberg-Marquardt DLS 气动优化、Prandtl 三维有限展长升力线与 SplitMix64 制造公差/粗糙度蒙特卡洛分析库。

- **Mooncakes 包**：[`yesuifengliu/airfoil@0.1.3`](https://mooncakes.io/docs/yesuifengliu/airfoil)（`moon add yesuifengliu/airfoil`）
- **GitHub 仓库**：[yesuifengliu01/moonbit-airfoil](https://github.com/yesuifengliu01/moonbit-airfoil)
- **编译器要求**：`moonc >= 1.0.0-rc3`（JS / Wasm-GC / Native 三后端 debug 与 `--release` 全量验证）
- **依赖与许可**：**零第三方运行时依赖**（仅依赖 `moonbitlang/core`）、零 C FFI、OSI **Apache-2.0**（[LICENSE](LICENSE) / [NOTICE](NOTICE) / [SOURCES.md](SOURCES.md)）

共 22 个 MoonBit 源码文件（9,398 LOC）与 16 个测试文件（2,333 LOC，总计 11,731 行纯 MoonBit 代码）。截至 2026-12-26，对 `mooncakes.io` 本地全量索引（4,130 个包）及 GitHub 公开 MoonBit 仓库按翼型/气动概念检索，除本项目已发布的 `yesuifengliu/airfoil` 外，未见同类翼型面元法、黏性边界层（$e^N$）与三维升力线求解库。

## 功能矩阵（Feature Matrix）

| 模块 | 核心能力 | 主要入口 / 源码 | 验证状态 |
| :--- | :--- | :--- | :---: |
| 几何 I/O 与参数化 | Selig/Lednicer `.dat` 双向解析与序列化（UTF-8 BOM/CRLF/1-based 诊断）、NACA 4/5 位数、Joukowsky/Kármán-Trefftz、15 套内置基准 | `dat_parser.mbt`, `geometry.mbt`, `benchmarks.mbt` | **PASS** |
| 面元法与压缩性 | 行缩放 LU 线性涡强流函数面元法、尖/钝后缘闭合、Prandtl-Glauert/Kármán-Tsien、$M_{cr}$ | `linear.mbt`, `panel.mbt` | **PASS** |
| 黏性边界层与尾流 | Thwaites + Drela-Giles $e^N$ / Michel 子面元转捩 + Head RK4 + Squire-Young + 尾流动量积分 + VII 耦合 | `boundary_layer.mbt` | **PASS** |
| 多段高升力与地面效应 | 任意 $K$ 段耦合求解（开缝襟翼 / 三段缝翼）+ 精确镜像法地面效应（残差 $< 10^{-14}$） | `multi_element.mbt` | **PASS** |
| CST 拟合与 DLS 优化 | Kulfan CST 参数化与拟合、Levenberg-Marquardt DLS 逆 $C_p$（2 步降残差 `50.6×`）与约束 $L/D$ 优化 | `cst_optimizer.mbt` | **PASS** |
| 3D 升力线与公差分析 | Glauert 薄翼、Prandtl 3D 有限展长机翼升力线、SplitMix64 制造公差与粗糙度蒙特卡洛 | `lifting_line.mbt`, `tolerance.mbt` | **PASS** |
| 审计、CLI 与离线报告 | 6 项守恒审计证书、极曲线 CI Diff、20 子命令 CLI（原子 `--save`）、4 类 SVG、XFOIL `.pol`、离线 HTML5 报告 | `audit.mbt`, `polar.mbt`, `svg.mbt`, `report_html.mbt`, `tools/airfoil.cjs` | **PASS** |

---

## 核心功能

- **标准翼型几何 I/O、参数化与预检**（`dat_parser.mbt`、`dat_writer.mbt`、`validate.mbt`、`geometry.mbt`、`benchmarks.mbt`）：
  - 自动识别并无损往返序列化 **Selig** 与 **Lednicer** `.dat` 坐标格式（兼容单首 UTF-8 BOM、CRLF/LF、`#`/`!` 注释与 1-based 行号诊断）。
  - 刚体旋转/平移/缩放不变的弦线归一化（`normalize_chord`）、余弦加密重分面（`repanel_cosine`）、厚度/弯度独立缩放（`scale_thickness_camber`）、平襟翼偏转（`deflect_flap`）及几何自交/前缘半径/后缘楔角/封闭面积预检。
  - **NACA 4 位数**（闭合/钝后缘）、**NACA 5 位数**（标准 `210..250` 与反弯度 `221..251`）、**Joukowsky** 与 **Kármán-Trefftz** 共形映射翼型及精确解析参考解（`joukowsky_exact`）；内置 **15 套**公开气动基准（含超临界 CST 翼型 `cst_supercritical`）。
- **线性涡强流函数面元法与亚声速压缩性**（`linear.mbt`、`panel.mbt`）：
  - 带行缩放部分主元与迭代精化的可复用稠密 LU 分解（`LUFactor`），一次分解后以 $\alpha = 0^\circ / 90^\circ$ 单位解叠加实现 $O(N)$ 任意迎角求解。
  - 完整支持尖后缘（三阶外推 + 库塔条件 $\gamma_0 + \gamma_N = 0$）与钝后缘源/涡闭合面元，以及 **Prandtl-Glauert** / **Kármán-Tsien** 压缩性修正和等熵临界马赫数 $M_{cr}$ 精确二分求解。
- **黏性积分边界层、Drela $e^N$ 转捩与尾流积分**（`boundary_layer.mbt`）：
  - 前缘驻点定位与上下表面分支积分：**Thwaites** 层流积分、**Drela-Giles (1987) $e^N$ 包络自然转捩**（支持任意 $N_{\text{crit}}$ 及 Mack 湍流度换算 `ncrit_from_turbulence`）与 **Michel** 转捩、**子面元分数插值转捩**（消除 VII 离散跳变）、强制转捩（`xtr_upper`/`xtr_lower`）、层流分离泡转捩、**Head** 卷吸法 RK4 湍流积分 + **Ludwieg-Tillmann** 摩阻、湍流分离检测、**Squire-Young** 后缘型阻分解、显式下游尾流动量积分校核（`integrate_wake_drag`）及平滑弦向位移表面 VII 耦合迭代。
- **多段高升力翼型与精确镜像法地面效应**（`multi_element.mbt`）：
  - 任意 $K \ge 1$ 段耦合线性涡强流函数求解器（`MultiElementSolver`），每段独立流函数 $\psi_{0,k}$、独立库塔条件与交叉诱导，支持双段开缝襟翼（`multi_element_slotted_flap`）与三段前缘缝翼 + 主翼 + 开缝襟翼（`multi_element_three_body`）及多段几何相交/嵌套检测。
  - 风轴系精确镜像法地面效应求解器（`analyze_ground_effect`），在地面 $y = -h$ 精确满足不可穿透流线条件（残差 $< 10^{-14}$），重现近地升力增强与经典 Tomotika (1933) 二维地面效应特性。
- **Kulfan CST 参数化与 Levenberg-Marquardt DLS 气动优化**（`cst_optimizer.mbt`）：
  - 精确 Bernstein 多项式与 Kulfan 类别函数参数化（`CstAirfoil`）、正则化最小二乘精确拟合（`fit_cst`，6 阶拟合 NACA 2412 均方根误差 `2.17e-4`）及内置超临界 CST 预设。
  - 带列平衡与信赖域步长裁剪的阻尼最小二乘（Levenberg-Marquardt DLS）**逆 $C_p$ 翼型设计**（`optimize_inverse_cp`，2 步迭代将 $C_p$ 残差压缩 `50.6×`）与**带厚度/力矩/目标升力约束的巡航 $L/D$ 气动优化**（`optimize_airfoil_ld`）。
- **Glauert 薄翼理论与 Prandtl 三维有限展长升力线**（`lifting_line.mbt`）：
  - Glauert (1926) 薄翼傅里叶弯度理论（`analyze_thin_airfoil`）计算 $A_0..A_3$、$\alpha_{L=0}$、$C_L$ 与 $C_{m,c/4}$。
  - 耦合二维面元与黏性边界层的 Prandtl 三维单翼升力线求解器（`solve_lifting_line`），支持椭圆与梯形/扭转机翼，计算展向环量 $\Gamma(\eta)$、局部升力 $c_l(\eta)$、诱导阻力 $C_{D,i}$、**Oswald 展弦比效率因子 $e$**、展向积分型阻 $C_{D,0}$、翼根弯矩系数与展向压心。
- **SplitMix64 制造公差/粗糙度分析、极曲线审计与离线可视化**（`tolerance.mbt`、`polar.mbt`、`audit.mbt`、`svg.mbt`、`report_html.mbt`）：
  - 跨后端逐比特确定性的 **SplitMix64** PRNG，支持单因素 RSS 灵敏度（厚度、弯度、安装角、$N_{\text{crit}}$、前缘粗糙度/虫击转捩惩罚）与蒙特卡洛合格率评估（`run_tolerance_sensitivity`、`run_monte_carlo_tolerance`）。
  - 极曲线扫描与气动导数、定升力反解（`solve_for_cl`）、6 项物理守恒审计证书（`audit_aero_result`）、CI 极曲线回归门禁（`compare_polars`），以及 4 类零依赖 SVG 图表（$C_p$、极曲线、多段翼型、三维展向载荷）、XFOIL `.pol` 与单文件离线 HTML5 工程仪表盘。

---

## 安装与快速开始

需要 MoonBit 工具链（`moonc >= 1.0.0-rc3`）；使用 Node CLI 或 JS 后端时需 Node.js 20+（推荐 24.x）。

### 作为 MoonBit 依赖库引入

```sh
moon add yesuifengliu/airfoil
```

```moonbit
// 1. 黏性耦合分析 (Drela e^N) + 6 项物理守恒审计
let foil = @airfoil.Airfoil::naca4("2412", n_panels=140)
let cond = @airfoil.FlowConditions::viscous(4.0, 1.0e6, mach=0.2, ncrit=9.0)
let res = @airfoil.analyze(foil, cond)
let audit = @airfoil.audit_aero_result(foil, res)

// 2. 双段开缝襟翼 + 精确镜像法地面效应
let multi = @airfoil.analyze_multi_element(
  @airfoil.multi_element_slotted_flap(flap_deflection_deg=22.0),
  @airfoil.FlowConditions::inviscid(4.0),
)
let ge = @airfoil.analyze_ground_effect(foil, 0.25, @airfoil.FlowConditions::inviscid(6.0))

// 3. Kulfan CST 拟合 + Prandtl 三维机翼升力线
let cst = @airfoil.fit_cst(foil, order=6)
let wing = @airfoil.Wing3D::tapered("Tapered-AR8", 8.0, 1.4, 0.6, twist_deg=-2.0)
let w3d = @airfoil.solve_lifting_line(wing, foil, @airfoil.FlowConditions::viscous(5.0, 2.5e6))
```

### 从源码构建与运行示例

```sh
git clone https://github.com/yesuifengliu01/moonbit-airfoil.git
cd moonbit-airfoil

# 检查格式、三后端编译与全部 89 项测试（debug + --release，含 7 项 README.mbt.md 文档测试）
moon fmt --check
moon check --target all --deny-warn
moon test --target js --deny-warn
moon test --target wasm-gc --deny-warn
moon test --target native --deny-warn
moon test --target js --release --deny-warn
moon test --target wasm-gc --release --deny-warn
moon test --target native --release --deny-warn

# 运行综合内置示例（NACA 2412、尾流积分、Joukowsky、多段翼型、地面效应、CST 与三维机翼）
moon run cmd/main --target wasm-gc

# 生成单文件离线 HTML5 气动工程报告
moon run cmd/render_report --target wasm-gc > naca2412_report.html
```

### Node.js 命令行工具（`tools/airfoil.cjs`，20 个子命令）

`--help` 无需构建；所有输出命令均支持原子独占写入 `--save <path>`（绝不覆盖已有文件，存在时返回退出码 `2`）：

```sh
node tools/airfoil.cjs --help
moon build --target js --release --deny-warn

# 基准列表、坐标校验与单点黏性分析（支持 --ncrit / --transition en|michel / --audit-gate）
node tools/airfoil.cjs benchmarks
node tools/airfoil.cjs validate examples/naca2412.dat
node tools/airfoil.cjs analyze examples/naca2412.dat --alpha 4 --re 1000000 --ncrit 9 --audit-gate

# 极曲线、定升力反解、CI 回归门禁与 XFOIL .pol 导出
node tools/airfoil.cjs polar naca2412 --alpha-start -4 --alpha-end 12 --alpha-step 2
node tools/airfoil.cjs cl naca2412 --target-cl 0.5 --re 1000000 --audit-gate
node tools/airfoil.cjs diff naca2412 naca2412 --flap-deg 10 --tol-cl 0.05
node tools/airfoil.cjs xfoil-pol naca2412 --alpha-start -4 --alpha-end 12 --alpha-step 2

# 多段高升力翼型、精确镜像法地面效应、Kulfan CST 拟合、DLS 逆 Cp 与巡航 L/D 气动优化
node tools/airfoil.cjs multi slotted_flap --alpha 4 --flap-deg 22 --re 2000000
node tools/airfoil.cjs multi three_body --alpha 6 --inviscid
node tools/airfoil.cjs ground-effect naca2412 --alpha 6 --height 0.25 --inviscid
node tools/airfoil.cjs cst-fit naca2412 --order 6
node tools/airfoil.cjs inverse-cp naca0012 naca2412 --alpha 3 --inviscid --max-iter 8
node tools/airfoil.cjs optimize naca0012 --alpha 3 --re 1500000 --min-thickness 0.10 --audit-gate

# Glauert 薄翼理论、Prandtl 三维机翼升力线与 SplitMix64 制造公差/粗糙度评估
node tools/airfoil.cjs thin naca2412 --alpha 4
node tools/airfoil.cjs wing3d naca2412 --planform tapered --span 8 --root-chord 1.4 --tip-chord 0.6 --twist-deg -2 --alpha 5 --re 2500000
node tools/airfoil.cjs tolerance naca2412 --alpha 4 --re 2000000 --trials 25 --seed 1337 --min-ld 60

# 导出 4 类零依赖 SVG 与单文件离线 HTML5 工程报告（支持原子独占 --save）
node tools/airfoil.cjs svg-cp naca2412 --alpha 4 --save naca2412_cp.svg
node tools/airfoil.cjs svg-polar naca2412 --alpha-start -4 --alpha-end 12 --save naca2412_polar.svg
node tools/airfoil.cjs svg-multi slotted_flap --alpha 4 --save slotted_flap.svg
node tools/airfoil.cjs svg-wing naca2412 --planform tapered --alpha 5 --save wing3d.svg
node tools/airfoil.cjs report naca2412 --alpha 4 --audit-gate --save report.html
```

退出码约定：`0` 成功/门禁通过，`2` 参数/UTF-8/IO/解析/求解/`EEXIST` 错误，`3` 审计证书或回归门禁未通过。

---

## 独立验证与精度实测

仓库内置三后端完整回归、**5 类独立 Python + NumPy 数学对照**与包归档检查（完整报告见 [VALIDATION.md](VALIDATION.md)）：

| 验证维度 | 实测结果 |
| --- | --- |
| MoonBit 全量测试（JS / Wasm-GC / Native debug + `--release`，`--deny-warn`） | **`89 / 89`** 全部通过（82 项单元/白盒/物理不变性测试 + 7 项 `README.mbt.md` 文档测试） |
| 白盒数学内核核验（`invariants_wbtest.mbt`） | 256 点 Gauss-Legendre 数值积分对照涡/源影响核 `< 1e-12`；Head $H \leftrightarrow H_1$ 逆映射 `< 1e-10` |
| NumPy 对照 1：单段 5 翼型面元法 | `max \|ΔCl\| = 3.08e-14`，`max \|ΔCm\| = 7.19e-15`，`max \|ΔCp\| = 1.30e-10` |
| NumPy 对照 2：双段开缝襟翼耦合面元法 | `CL = 2.2737`，`\|ΔCl_total\| = 7.59e-14`，`\|ΔCm\| = 2.98e-14`，`max \|ΔCl_elem\| = 4.71e-14` |
| NumPy 对照 3：镜像法地面效应（`h/c = 0.25`） | `CL/CL_∞ = 1.1238`，`\|ΔCl\| = 8.82e-14`，地面流线残差 `3.28e-15` |
| NumPy 对照 4：Prandtl 三维升力线（`AR = 8` 梯形扭转翼） | `CL_3D = 0.5897`，`Oswald e = 0.9810`，`ΔCL = 0.0`、`ΔCDi = 0.0`、`Δe = 0.0` |
| 精确解析 Joukowsky 共形对照（140 面元） | 对称翼型 `α = 5°` 相对误差 `0.022%`；弯度翼型 `α = 4°` 相对误差 `0.80%` |
| 三后端交叉一致性（`examples/public_consumer` / `tools/ci-public-consumer.py`，37 项字段） | 独立外部模块 JS vs Wasm-GC vs Native **最大相对偏差 `6.05e-11`**（5 次中位数 Release 耗时：Wasm-GC `177.15 ms` / Native `204.27 ms` / JS `283.63 ms`） |
| 15 套内置基准 6 项物理守恒审计（无黏 + 黏性耦合） | **`30 / 30`** 全部 `PASS` |
| Node CLI 真实进程契约门禁（`tools/ci-consumers.py`） | **`37 / 37`** 通过（覆盖 20 个子命令、`--stdin`、原子独占 `--save` 防覆盖与错误退出码） |
| Mooncakes 归档与变异拒绝门禁（`tools/ci-package.py`） | 58 项纯净归档完整校验（OSI Apache-2.0 `LICENSE` SHA-256 逐字节校验 + `.moonignore` 零 `verification/`/Python 泄漏）+ 11 类恶意/残缺变异体全部拒绝 |

---

## 明确适用边界

本库面向**定常亚声速（$M_\infty < 0.92$）**二维单段/多段翼型、地面效应、翼型优化与三维大展弦比无后掠有限展长机翼的工程评估与教学设计，不包含跨声速激波捕捉、非定常动态失速、多段翼型尾迹-边界层融合（confluent boundary layer）、大后掠三角翼涡升力或完整 RANS/LES Navier-Stokes CFD 求解。

---

## 开源许可与参考来源

- 许可证：**Apache-2.0**（[LICENSE](LICENSE)，官方 OSI 原文；归属说明见 [NOTICE](NOTICE)）。
- 全部代码为原创 Clean-Room MoonBit 实现，算法与公式依据公开经典气动与数值优化文献（完整引用见 [SOURCES.md](SOURCES.md)）。
