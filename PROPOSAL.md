# MoonBit Airfoil 项目申报书

## 1. 项目名称

MoonBit Airfoil：亚声速翼型面元法、黏性边界层（Drela $e^N$）、多段高升力/地面效应、CST-DLS 气动优化与三维机翼升力线求解库（模块名 `yesuifengliu/airfoil`）

## 2. 项目简介

MoonBit Airfoil 是用纯 MoonBit（`moonc >= 1.0.0-rc1`，已通过 `moonc v1.0.0-rc3` 全量验证；22 个源码文件 `9,398` LOC + 16 个测试文件 `2,333` LOC，共 `11,731` 行纯 MoonBit 代码）构建的航空气动分析、优化与公差验证引擎及命令行工具链。项目覆盖工业标准 Selig / Lednicer `.dat` 翼型坐标双向解析、NACA 4/5 位数与 Joukowsky / Kármán-Trefftz 共形翼型及 15 套公开气动基准；核心实现可复用行缩放主元 LU 线性涡强流函数面元法（尖/钝后缘闭合、单位迎角叠加、Prandtl-Glauert / Kármán-Tsien 压缩性与等熵临界马赫数 $M_{cr}$）、Thwaites 层流 + Drela-Giles (1987) $e^N$ 包络与 Michel 子面元分数转捩 + Head 卷吸 RK4 湍流 + Squire-Young 型阻 + 显式下游尾流动量积分及平滑弦向 VII 耦合；进一步扩展至任意 $K$ 段高升力翼型（前缘缝翼 + 主翼 + 开缝襟翼）、精确镜像法地面效应、Kulfan CST 参数化与 Levenberg-Marquardt DLS 逆 $C_p$/巡航 $L/D$ 气动优化、Glauert 薄翼理论与耦合二维黏性型阻的 Prandtl 三维有限展长机翼升力线、SplitMix64 制造公差与前缘粗糙度蒙特卡洛合格率分析、6 项物理守恒审计证书、极曲线 CI 回归门禁，以及 4 类零依赖 SVG、XFOIL `.pol` 与单文件离线 HTML5 工程报告。核心零第三方运行时依赖、零 C FFI，支持 JS / Wasm-GC / Native 三后端数值一致运行。

## 3. 项目方向与通用性说明

- **方向**：基础科学计算库 / 航空气动仿真与优化内核 / 工程 CI 质量审计工具链。
- **通用性**：所有求解器完全独立于特定翼型，支持任意合规 Selig/Lednicer `.dat`、NACA 4/5 位数、共形映射及 CST 翼型，内置 **15 套**覆盖对称/高弯度/厚翼/反弯度/共形/襟翼/超临界截面的公开基准；既可作为纯 MoonBit 库嵌入浏览器 Wasm-GC 交互式气动设计平台或原生计算服务，也可通过 `js/` 外部库与 20 个子命令的 `tools/airfoil.cjs` Node CLI（含原子独占 `--save` 写盘保护）接入自动化气动优化与回归门禁。
- **生态查重与相邻包对比（核查日期：`2026-12-26`）**：截至 `2026-12-26`，对 `mooncakes.io` 本地全量索引（`4,130` 个已发布包）及 GitHub 公开 `language:MoonBit` 仓库按概念词（`airfoil`、`aerodynamics`、`xfoil`、`panel-method`、`boundary-layer`、`lifting-line`、`naca`、`wing`）进行检索，除本项目已发布的 `yesuifengliu/airfoil` 外，命中的 0 个包涉及翼型面元法、积分边界层转捩、CST 气动优化或三维机翼升力线（`wing` 仅匹配加密与并发检验包中的非航空词根）。生态中流体与航空航天相邻包的定位差异及协同场景如下：

| 相邻 Mooncakes 包 | 核心定位 | 与 `yesuifengliu/airfoil` 的核心差异 | 实际生态衔接场景 |
| --- | --- | --- | --- |
| `zhsyutt/moonbit-lbm@0.2.1` | D2Q9 格子玻尔兹曼流体模拟核 | 网格离散 LBM 流体演化；不包含翼型 `.dat` I/O、线性涡强面元法、$e^N$ 边界层或 CST 优化 | 可作为高雷诺数/非定常流场校核端，与 `airfoil` 生成的翼型轮廓与亚声速升阻极曲线交叉比对 |
| `HK-SHAO/sfengine@0.1.2` | 面向 Wasm 的流体与粒子渲染数值核 | 侧重交互可视化流体/粒子轨迹计算；不提供航空翼型气动系数、$M_{cr}$ 与守恒审计 | 可消费 `airfoil` 的 Wasm-GC 翼型几何、面元速度场与 $C_p$ 分布构建浏览器实时流场可视化 |
| `jshsj124/moonaerowx@0.1.0` | 航空气象报文（METAR/TAF）解析工具 | 面向航路与机场气象文本解析；不涉及翼型/机翼空气动力学求解 | 可将实测大气密度、温度与高度换算为雷诺数 $Re$ 和马赫数 $M_\infty$，驱动 `airfoil` 评估结冰/虫击粗糙度与起降升力裕度 |
| `jjyiiuy/moonbit-orbit@0.1.1` | 航天器轨道力学与任务计算库 | 面向空间轨道动力学；不覆盖大气层内亚声速翼型与三维升力线 | 与 `airfoil` 分别覆盖轨道段与大气层内滑翔/巡航气动段，共同完善 MoonBit 航空航天科学计算拼图 |

## 4. 预期使用场景

1. **标准 `.dat` 翼型黏性气动分析、极曲线扫描与 6 项守恒审计**：
   导入任意 Selig/Lednicer `.dat` 或基准翼型，调用 `analyze`（支持 Drela $e^N$ $N_{\text{crit}}$、Michel 与强制转捩）、`integrate_wake_drag`、`run_polar_sweep`、`solve_for_cl` 与 `audit_aero_result`（或 CLI `analyze/polar/cl/xfoil-pol/svg-cp/svg-polar/report`），输出 $C_L / C_D / C_{D,\text{wake}} / C_M / M_{cr} / x_{ac}$、XFOIL `.pol`、SVG 图表与单文件离线 HTML5 工程仪表盘。
2. **高升力多段翼型、地面效应与三维有限展长机翼初步设计**：
   通过 `MultiElementSolver` / CLI `multi` 评估前缘缝翼/主翼/开缝襟翼的耦合增升并导出多段 SVG（`svg-multi`），通过 `analyze_ground_effect` / CLI `ground-effect` 分析近地飞行器（WIG）与着陆拉平地面效应（地面流线残差 $< 10^{-14}$），并通过 `analyze_thin_airfoil` 与 `solve_lifting_line` / CLI `thin`/`wing3d`/`svg-wing` 将二维翼型特性耦合至任意展弦比、根梢比与几何扭转的三维机翼，计算诱导阻力 $C_{D,i}$、Oswald 效率因子 $e$ 与总 $(L/D)_{3D}$。
3. **Kulfan CST 参数化反设计、巡航 $L/D$ 气动优化与制造公差合格率评估**：
   用 `fit_cst` / CLI `cst-fit` 将任意翼型压缩为低维 Bernstein 权重，调用 `optimize_inverse_cp` / CLI `inverse-cp` 或 `optimize_airfoil_ld` / CLI `optimize`（带厚度下限、力矩包络与目标升力约束）完成气动修形，并结合 `run_tolerance_sensitivity`、`run_monte_carlo_tolerance` / CLI `tolerance`（SplitMix64）与 `compare_polars` / CLI `diff` 在 CI 中量化制造偏差、前缘粗糙度/虫击损失与方案回归门禁。

## 5. 拟实现的核心功能（均已实现并通过验证）

- **规范内核心能力（In-Spec Core Scope）**：
  - **几何 I/O、面元法与黏性边界层**：Selig/Lednicer `.dat` 双向解析与序列化（兼容 UTF-8 BOM、CRLF/LF、注释与 1-based 行号诊断）、NACA 4/5 位数与 Joukowsky/Kármán-Trefftz 共形生成、15 套内置基准、刚体不变弦线归一化与平襟翼偏转；行缩放 LU 线性涡强流函数面元法（尖/钝后缘闭合、单位迎角叠加、Prandtl-Glauert/Kármán-Tsien 压缩性与等熵 $M_{cr}$）；Thwaites + Drela-Giles $e^N$ / Michel 子面元分数转捩 + Head RK4 + Ludwieg-Tillmann + Squire-Young + 显式下游尾流动量积分及平滑弦向 VII 耦合。
  - **高升力、地面效应、优化、三维机翼与公差可视化**：任意 $K$ 段耦合面元求解与几何相交/嵌套检测；风轴系精确镜像法地面效应；Kulfan CST 拟合与 Levenberg-Marquardt DLS 逆 $C_p$ / 约束 $L/D$ 优化；Glauert 薄翼理论与耦合黏性型阻的 Prandtl 三维机翼升力线；SplitMix64 制造公差 RSS 灵敏度与蒙特卡洛合格率；6 项守恒审计证书、极曲线回归 Diff、20 子命令 CLI（`tools/airfoil.cjs`，原子独占 `--save`）、4 类零依赖 SVG、XFOIL `.pol` 与单文件离线 HTML5 工程报告。
- **验证与实测精度（`moonc v1.0.0-rc3` 全绿）**：
  - JS / Wasm-GC / Native 三后端 **`89 / 89`** 测试（含 `invariants_wbtest.mbt` 中 8 项白盒 256 点高斯积分/核函数不变量与 7 项 `README.mbt.md` 文档测试，`--deny-warn`）及 15 基准 6 项守恒审计 **`30 / 30`** 全绿。
  - 独立 Python + NumPy 5 类对照（`verification/verify_oracle.py`）实测：单段 5 翼型 `max |ΔCl| = 3.08e-14`、`max |ΔCm| = 7.19e-15`、`max |ΔCp| = 1.30e-10`；双段开缝襟翼 `|ΔCl| = 7.59e-14`；镜像法地面效应 `|ΔCl| = 8.82e-14`（地面流线残差 `3.28e-15`）；Prandtl 三维升力线 `ΔCL = ΔCDi = Δe = 0.0`；Joukowsky 140 面元对称翼型相对误差 `0.022%`、弯度翼型 `0.80%`；DLS 逆 $C_p$ 2 步降低残差 **`50.6×`**。
  - 独立外部模块消费验证（`tools/ci-public-consumer.py` 经 `moon work` 隔离构建 `examples/public_consumer`）：JS / Wasm-GC / Native 三后端 37 项字段最大相对偏差 **`6.05e-11`**；5 次中位数 Release 端到端耗时（`tools/bench_perf.py`）：Wasm-GC **`177.15 ms`**、Native **`204.27 ms`**、JS **`283.63 ms`**。
  - `tools/ci-consumers.py` **37 / 37**（20 子命令）与 `tools/ci-package.py`（58 文件纯净归档 + `.moonignore` 零 `verification/`/`.py` 泄漏 + 11 类恶意/残缺变异拒绝）全部通过。
- **规范外非目标边界（Out-of-Spec Non-Goals）**：
  本库适用范围明确限定为定常亚声速（$M_\infty < 0.92$）二维单/多段翼型、地面效应与大展弦比无后掠三维升力线工程评估；跨声速激波捕捉、非定常动态失速、多段尾迹-边界层融合（confluent boundary layer）、大后掠三角翼涡升力以及完整 RANS/LES Navier-Stokes CFD 签核属于规范外非目标边界，不纳入本库范围。

## 6. 项目原创性说明

全部 MoonBit 求解器源码、`.dat` 解析/序列化器、几何预检、稠密 LU、线性涡强面元与多段/镜像法内核、Thwaites/Drela $e^N$/Head/Squire-Young 边界层与尾流积分引擎、Kulfan CST 与 Levenberg-Marquardt DLS 优化器、Glauert/Prandtl 三维升力线、SplitMix64 公差引擎、CLI 包装、SVG/HTML 渲染器及 5 类 NumPy 对照脚本均为**原创 Clean-Room 实现**，不拷贝或链接 XFOIL 或任何第三方气动源码，不是既有气动软件的代码移植。

## 7. 依赖与参考项目说明

- **运行时依赖**：零第三方运行时依赖（仅依赖 MoonBit 标准库 `moonbitlang/core`）。
- **算法与文献参考**：基于公开经典航空与数值优化教材文献（Abbott & von Doenhoff 1959、Drela & Giles 1987、Drela 1989、Tomotika 1933、Katz & Plotkin 2001、Moran 1984、Thwaites 1949、Michel 1951、Head 1958、Ludwieg & Tillmann 1949、Squire & Young 1938、Kulfan 2008、Glauert 1926、Prandtl 1918、Levenberg-Marquardt、SplitMix64），完整出处见仓库 `SOURCES.md` 与 `NOTICE`。
- **外部离线对照工具（未链接、未拷贝、未随包分发）**：`Python 3 + NumPy`（`verification/verify_oracle.py`，`BSD-3-Clause`），仅用于离线与 CI 独立数学对照验证；根目录 `.moonignore` 强制从 `mooncakes.io` 归档中排除 `verification/` 与 `tools/*.py`，并由 `tools/ci-package.py` 11 类变异门禁机械验证。
- **本项目许可证**：`Apache-2.0`（根目录 `LICENSE` 为 OSI 官方逐字节原文，经 `.gitattributes` 锁定 LF 行尾并由 CI 持续校验 SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`；附 `NOTICE`）。

## 8. GitHub 仓库与提交记录

- **仓库链接**：https://github.com/yesuifengliu01/moonbit-airfoil
- **Mooncakes 包**：https://mooncakes.io/docs/yesuifengliu/airfoil （已发布 `yesuifengliu/airfoil@0.1.2`，`build_status: success`，支持 `moon add yesuifengliu/airfoil`）
- **提交记录与 CI**：`main` 分支包含清晰的阶段性原子提交，内置完整 `.github/workflows/ci.yml`（覆盖 `tools/check-moonc-version.py` `moonc >= 1.0.0-rc1` 下限且通过 `moonc v1.0.0-rc3` 全量验证、`moon fmt --check`、全部 4 份 `.mbti` 一致性、三后端 `--deny-warn` 检查 / 89 项测试 / Release 构建、58 文件纯净归档 + `.moonignore` 零 `verification/`/`.py` 泄漏 + 11 类变异拒绝的 `tools/ci-package.py`、37 项 20 子命令 CLI 契约 `tools/ci-consumers.py`、三后端独立外部消费验证 `tools/ci-public-consumer.py`、5 次中位数 Release 性能基准 `tools/bench_perf.py`、`cmd/main` / `cmd/render_report` 独立示例与 5 类 Python+NumPy 对照 `verification/verify_oracle.py`，完整实测数据见 `VALIDATION.md`）。
