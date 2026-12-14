# 主动脉夹层截面提取工具 (3D Slicer 插件)

**Aortic Dissection Cross-Section Extraction** — 3D Slicer 脚本化模块。

沿主动脉中心线，自动定位夹层的**起点（近端）**与**终点（远端）**，在这两处**垂直于中心线**按可配置步距/张数批量提取横截面，按统一窗宽/窗位导出 8-bit PNG，并输出几何/形态学清单 `manifest.csv`。

---

## 功能概览

1. **自动提取中心线**：调用 VMTK *Extract Centerline*，在**整个主动脉管腔（真腔 ∪ 假腔）**上建线（受压真腔单独建线易偏/断，并集更稳）。端点可自动（最大连通域 PCA 主轴两端）或手动指定（放 2 点）。
2. **自动定位夹层起止点**：沿中心线逐层扫描垂直截面，仅统计**与包含中心点的真腔连通域相邻**的假腔像素（8 mm 邻接、≥3 体素），首次出现=起点、末次出现=终点；也可手动放 2 点指定。
3. **垂直截面采样**：起点、终点各取 `2n+1` 张（默认 n=5 → 11 张），相邻间隔 = 步距（默认 1 mm），切面法向取中心线 ±5 mm 窗口 PCA 切线（平滑不乱跳）。
4. **统一窗宽/窗位导出**：全部截面按同一 WW/WL 线性映射到 0–255，跨切片/跨病例灰度可比；可选导出真腔绿/假腔红轮廓叠加图。
5. **形态学测量**：每张截面自动计算真腔/假腔的面积、周长、最大径、最小径，写入 `manifest.csv`（不在图上画线，输出图保持纯净）。
6. **3D 可视化**：每个采样位置在 3D 视图生成平面模型并贴上截面图，沿中心线排开；中心线以黄色曲线显示。
7. **批处理**：按文件夹成对读取病例，支持单病例生成与全部批量生成，中/英文界面即时切换。

完整操作手册见 [使用说明.md](使用说明.md)。

## 环境要求

| 项 | 要求 |
|---|---|
| 3D Slicer | 5.8.1（实测版本；其他 5.x 原则上可用） |
| SlicerVMTK 扩展 | **必装**（提供 Extract Centerline 模块） |
| Python 依赖 | numpy、Pillow（缺 Pillow 时插件自动 pip 安装）；scipy 可选（无则用回退判据） |
| 操作系统 | Windows / Linux / macOS |

**安装 VMTK**（二选一）：

- 图形界面：`View > Extensions Manager > Install Extensions`，搜索 **VMTK**（SlicerVMTK）→ Install → 重启 Slicer。
- Python 控制台（`View > Python Console`）：
  ```python
  em = slicer.app.extensionsManagerModel()
  em.interactive = False
  em.updateExtensionsMetadataFromServer(True, True)
  em.downloadAndInstallExtensionByName('SlicerVMTK', True, True)
  slicer.util.restart()
  ```

## 安装本插件

1. 下载本仓库（或 release 压缩包）到本地。
2. 打开 Slicer → `Edit > Application Settings > Modules`。
3. 在 `Additional module paths` 点 `Add`，选择本仓库中的 `AortaDissectionSlicer` 文件夹。
4. 重启 Slicer。
5. 在 `Modules` 菜单 **Medical Computing** 分类下找到 **Aortic Dissection Cross-Section Extraction**。

## 数据要求

插件按**文件夹成对**工作（nnU-Net 命名风格）：

```
影像文件夹/  CASE_1_0000.nii.gz  CASE_2_0000.nii.gz  …
分割文件夹/  CASE_1.nii.gz       CASE_2.nii.gz       …
```

- 影像文件名须以 `_0000.nii.gz` 或 `_0000.nii` 结尾；去掉该后缀得到病例名，在分割文件夹中找同名 `.nii.gz` / `.nii`；找不到配对的文件会被静默跳过。
- 标签约定：**假腔 = 1，真腔 = 2，背景 = 0**（可在界面修改，按体素值识别，不依赖段名称/顺序）。
- mask 与影像必须空间配准（同尺寸/方向/原点/间距）。
- 默认输出目录：`~/AortaDissection_PNG`，可自行指定。

## 快速开始

1. 选择 **影像文件夹 / 分割文件夹 / 输出文件夹** → 点 **载入数据集**。
2. 下拉框或 **◀ 上一对 / 下一对 ▶** 选择病例。
3. （可选）点 **显示 3D Mask** 检查分割。
4. 点 **预览起点截面** 调整窗宽/窗位（弹窗显示当前 WW/WL 与起点弧长）。
5. 点 **生成当前病例**。
6. 参数调好后可点 **批量生成全部 (自动模式)** 处理全部病例（已生成的跳过，除非勾选「已生成则覆盖」）。

输出结构：

```
<输出文件夹>/
└── CASE_1/
    ├── start/   00.png … {2n}.png   (+ 00_overlay.png …)
    ├── end/     00.png … {2n}.png   (+ 00_overlay.png …)
    └── manifest.csv
```

## 主要参数

| 参数 | 默认 | 含义 |
|---|---|---|
| 真腔标签值 / 假腔标签值 | 2 / 1 | 分割中的标签值 |
| 窗宽 WW / 窗位 WL | 600 / 200 | CTA 血管窗，作用于所有截面的灰度映射 |
| 步距 (mm) | 1.0 | 相邻截面沿中心线的弧长间隔 |
| 每侧张数 n | 5 | 每锚点输出 2n+1 张 |
| 截面 FOV (mm) | 60 | 每张截面视野边长 |
| 输出分辨率 (px) | 256 | 像素尺寸 = FOV / 分辨率 |
| 导出轮廓叠加图 | 开 | 额外输出 `NN_overlay.png`（绿=真腔，红=假腔） |
| 3D 可视化截面 | 开 | 3D 视图生成贴图平面并显示中心线 |
| 手动指定中心线端点 | 关 | 勾选后选标记点节点放 2 点（近端/远端） |
| 手动指定夹层起止点 | 关 | 勾选后选标记点节点放 2 点（起点/终点） |

> 批量生成固定使用**自动模式**，手动标记点仅对「生成当前病例」生效（勾选手动时批量前会弹窗提醒）。

## 常见问题（摘要）

- **未检测到 VMTK** → 安装 SlicerVMTK 并重启。
- **没找到成对文件** → 检查影像 `_0000` 后缀、分割同名、文件夹是否选对。
- **中心线走形扭曲 / 自动起止不准** → 勾选对应的手动选项放 2 点后使用「生成当前病例」。
- **VMTK 报 degenerate triangles / Unable to factor linear system** → 插件已内置 3 次重试梯度（平滑/抽稀/端点反转）；仍失败请改用手动中心线端点。
- **已生成的病例不重新生成** → 勾选「已生成则覆盖」。

更多问题与算法细节见 [使用说明.md](使用说明.md)。

## 仓库结构

```
.
├── AortaDissectionSlicer/
│   └── AortaDissectionSlicer.py   # 插件源码（单文件脚本化模块）
├── README.md                      # 项目简介（本文件）
└── 使用说明.md                     # 完整使用说明
```

## 依赖与致谢

- [3D Slicer](https://www.slicer.org/)
- [SlicerVMTK](https://www.vmtk.org/)（Extract Centerline）
- 作者：WenYiDa WangJue Group
