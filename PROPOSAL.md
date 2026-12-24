# MoonBit Airfoil 项目概要

MoonBit Airfoil（模块名 `yesuifengliu/airfoil`，仓库 `yesuifengliu01/moonbit-airfoil`）是一个纯 MoonBit 实现的亚声速翼型面元法、黏性边界层、多段高升力翼型、地面效应、CST 气动优化、三维有限展长机翼升力线与制造公差蒙特卡洛分析引擎。

- **技术栈**：纯 MoonBit（`moonc >= 1.0.0-rc1`，22 个源码文件 8,986 LOC + 16 个测试文件 2,191 LOC，共 11,177 LOC），零第三方运行时依赖，零 C FFI，支持 JS / Wasm-GC / Native 三后端一致运行。
- **核心能力**：Selig/Lednicer `.dat` 双向解析；NACA 4/5 位数、Joukowsky/Kármán-Trefftz 共形翼型与 15 套公开基准；可复用行缩放 LU 线性涡强流函数面元法与 Prandtl-Glauert/Kármán-Tsien 压缩性修正；Thwaites + Drela-Giles $e^N$（分数插值转捩）/Michel + Head RK4 + Squire-Young + 显式尾流积分及 VII 耦合；多段高升力翼型（前缘缝翼 + 主翼 + 开缝襟翼）与精确镜像法地面效应；Kulfan CST 参数化与 Levenberg-Marquardt DLS 逆 $C_p$ / 约束 $L/D$ 气动优化；Glauert 薄翼理论与 Prandtl 三维有限展长升力线；SplitMix64 制造公差与前缘粗糙度蒙特卡洛合格率分析；6 项物理守恒审计、CI 回归门禁、4 类零依赖 SVG 与单文件离线 HTML5 报告。
- **验证保障**：三后端 **89/89** 测试（含 8 项白盒高斯积分/核函数不变量与 7 项 `README.mbt.md` 文档测试，`--deny-warn`）、5 类独立 Python+NumPy 数学对照（单段 `3.08e-14`、多段 `7.59e-14`、地面效应 `8.82e-14`、三维升力线 `0.0`、三后端 37 字段最大相对偏差 `6.05e-11`）、37 项 Node CLI 真实进程契约门禁（20 个子命令 + 原子独占 `--save`）、Mooncakes 62 文件归档 + 7 项变异拒绝门禁及完整 GitHub Actions CI。
