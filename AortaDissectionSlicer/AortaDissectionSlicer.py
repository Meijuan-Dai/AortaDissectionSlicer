# -*- coding: utf-8 -*-
"""
主动脉夹层垂直截面提取工具 (3D Slicer 插件)

流程:
  1. 用 VMTK 的 Extract Centerline 从真腔(默认 label 2)自动提取中心线;
  2. 把假腔(默认 label 1)投影到中心线弧长上, 自动定位夹层起点/终点;
  3. 在起点和终点两处, 垂直于中心线, 按步距(默认 1mm)向两侧各取 n 张(默认 5)横截面;
  4. 按可调窗宽/窗位归一化导出 PNG, 并写 manifest.csv。

作者: Jue Wang Research Group, The First Affiliated Hospital of Wenzhou Medical University（温州医科大学附属第一医院王珏课题组）；基于 demo/01_get_png.py 重写，使用 Claude (Anthropic) 辅助开发。
"""

import os
import csv

import vtk
import qt
import ctk
import slicer
import numpy as np
import vtk.util.numpy_support as numpy_support
from slicer.ScriptedLoadableModule import *

try:
    from PIL import Image, ImageDraw, ImageFont
except ImportError:
    slicer.util.pip_install("Pillow")
    from PIL import Image, ImageDraw, ImageFont


# ==========================================================
# 插件基础信息
# ==========================================================
class AortaDissectionSlicer(ScriptedLoadableModule):
    def __init__(self, parent):
        ScriptedLoadableModule.__init__(self, parent)
        self.parent.title = "Aortic Dissection Cross-Section Extraction"
        self.parent.categories = ["Medical Computing"]
        self.parent.dependencies = []
        self.parent.contributors = ["Jue Wang Research Group, The First Affiliated Hospital of Wenzhou Medical University"]
        self.parent.helpText = (
            "自动提取主动脉中心线(VMTK), 按假腔范围定位夹层起止点, "
            "在起止点处垂直中心线按可配置步距/张数提取横截面 PNG, 支持窗宽窗位调节。"
        )
        self.parent.acknowledgementText = "依赖 SlicerVMTK 扩展(Extract Centerline)。"


# ==========================================================
# 多语言 (i18n)
# ==========================================================
TR = {
    "zh": {
        "lang": "语言 / Language",
        "sec_data": "数据集",
        "image_dir": "影像文件夹",
        "mask_dir": "分割文件夹",
        "out_dir": "输出文件夹",
        "browse": "选择…",
        "load_ds": "载入数据集",
        "case": "病例",
        "prev": "◀ 上一对",
        "next": "下一对 ▶",
        "pair_none": "未载入数据集",
        "gen_yes": "已生成",
        "gen_no": "未生成",
        "sec_label": "标签",
        "true_label": "真腔标签值",
        "false_label": "假腔标签值",
        "sec_param": "采样与窗位参数",
        "ww": "窗宽 WW",
        "wl": "窗位 WL",
        "step": "步距 (mm)",
        "n": "每侧张数 n",
        "fov": "截面 FOV (mm)",
        "px": "输出分辨率 (px)",
        "overlay": "导出轮廓叠加图 (绿=真腔, 红=假腔)",
        "show3d": "3D 可视化截面",
        "annotate": "测量并标注 面积/周长/最大最小径 (写入 manifest)",
        "sec_manual": "中心线 / 起止 (可选手动)",
        "cl_manual": "手动指定中心线端点 (放2点: 近端/远端)",
        "cl_pts": "中心线端点",
        "dr_manual": "手动指定夹层起止点 (放2点)",
        "dr_pts": "起止标记点",
        "sec_action": "操作",
        "overwrite": "已生成则覆盖",
        "show_mask": "显示 3D Mask",
        "preview": "预览起点截面",
        "generate": "生成当前病例",
        "gen_all": "批量生成全部 (自动模式)",
        "msg_no_pairs": "在所选文件夹里没找到成对的 影像(_0000)/分割 文件。",
        "msg_need_pair": "请先载入数据集并切换到一对 影像/分割。",
        "msg_need_out": "请先选择输出文件夹。",
        "msg_manual_range": "手动起止: 请放置 2 个标记点 (第1=起点, 第2=终点)。",
        "msg_manual_cl": "手动中心线端点: 请放置 2 个标记点 (近端/远端)。",
        "msg_seg_ids": "分割里没能自动认出 真腔/假腔 两个段, 请检查 mask 是否含 2 个标签。",
        "msg_regen": "病例 %s 已生成, 是否重新生成?",
        "msg_done": "完成! 共导出 %d 张到:\n%s",
        "msg_fail": "失败: %s",
        "msg_batch_done": "批量完成: 成功 %d / 共 %d 例。",
        "msg_failed": "失败列表:",
        "preview_title": "起点中心截面预览  ",
    },
    "en": {
        "lang": "语言 / Language",
        "sec_data": "Dataset",
        "image_dir": "Image folder",
        "mask_dir": "Mask folder",
        "out_dir": "Output folder",
        "browse": "Browse…",
        "load_ds": "Load dataset",
        "case": "Case",
        "prev": "◀ Prev",
        "next": "Next ▶",
        "pair_none": "No dataset loaded",
        "gen_yes": "generated",
        "gen_no": "not generated",
        "sec_label": "Labels",
        "true_label": "True-lumen label",
        "false_label": "False-lumen label",
        "sec_param": "Sampling & window",
        "ww": "Window Width",
        "wl": "Window Level",
        "step": "Step (mm)",
        "n": "Slices per side n",
        "fov": "Section FOV (mm)",
        "px": "Resolution (px)",
        "overlay": "Export contour overlay (green=true, red=false)",
        "show3d": "3D plane visualization",
        "annotate": "Measure & annotate area/perimeter/diameters (to manifest)",
        "sec_manual": "Centerline / range (optional manual)",
        "cl_manual": "Manual centerline endpoints (place 2: proximal/distal)",
        "cl_pts": "Centerline endpoints",
        "dr_manual": "Manual dissection range (place 2 points)",
        "dr_pts": "Range markers",
        "sec_action": "Actions",
        "overwrite": "Overwrite if already generated",
        "show_mask": "Show mask in 3D",
        "preview": "Preview start section",
        "generate": "Generate current case",
        "gen_all": "Generate all (auto mode)",
        "msg_no_pairs": "No paired image(_0000)/mask files found in the selected folders.",
        "msg_need_pair": "Load a dataset and switch to an image/mask pair first.",
        "msg_need_out": "Please choose an output folder first.",
        "msg_manual_range": "Manual range: place 2 markers (1st=start, 2nd=end).",
        "msg_manual_cl": "Manual centerline: place 2 markers (proximal/distal).",
        "msg_seg_ids": "Could not auto-detect true/false lumen segments. Check the mask has 2 labels.",
        "msg_regen": "Case %s is already generated. Regenerate?",
        "msg_done": "Done! Exported %d images to:\n%s",
        "msg_fail": "Failed: %s",
        "msg_batch_done": "Batch done: %d / %d cases succeeded.",
        "msg_failed": "Failures:",
        "preview_title": "Start section preview  ",
    },
}


# ==========================================================
# 用户界面 (Widget)
# ==========================================================
class AortaDissectionSlicerWidget(ScriptedLoadableModuleWidget):
    def setup(self):
        ScriptedLoadableModuleWidget.setup(self)
        self.logic = AortaDissectionSlicerLogic()

        # 状态
        self.lang = "zh"
        self._reg = []          # (widget, "text"|"tip", key) 用于语言切换重译
        self.imageDir = ""
        self.maskDir = ""
        self.saveDir = os.path.join(os.path.expanduser("~"), "AortaDissection_PNG")
        self.pairs = []         # [(caseID, imgPath, maskPath)]
        self.curIndex = 0
        self._navGuard = False        # 程序性改下拉框时屏蔽其信号
        self.curImageNode = None
        self.curLabelNode = None      # 算法用 LabelMap (值 0/1/2, 真腔=2)
        self.curMaskNode = None       # 显示/3D 用 Segmentation 节点

        # ---------- 语言 ----------
        langRow = qt.QHBoxLayout()
        self.langLabelW = qt.QLabel(self.tr("lang"))
        self._reg.append((self.langLabelW, "text", "lang"))
        self.langCombo = qt.QComboBox()
        self.langCombo.addItem("中文")
        self.langCombo.addItem("English")
        self.langCombo.connect("currentIndexChanged(int)", self.onLangChanged)
        langRow.addWidget(self.langLabelW)
        langRow.addWidget(self.langCombo)
        langRow.addStretch(1)
        self.layout.addLayout(langRow)

        # ---------- 数据集 ----------
        f = self._sec("sec_data")
        self.imageDirLabel = qt.QLabel("-"); self.imageDirLabel.setWordWrap(True)
        self.maskDirLabel = qt.QLabel("-"); self.maskDirLabel.setWordWrap(True)
        self.outDirLabel = qt.QLabel(self.saveDir); self.outDirLabel.setWordWrap(True)
        bImg = self._btn("browse"); bImg.connect('clicked()', self.onPickImageDir)
        bMask = self._btn("browse"); bMask.connect('clicked()', self.onPickMaskDir)
        bOut = self._btn("browse"); bOut.connect('clicked()', self.onPickOutDir)
        f.addRow(self._lbl("image_dir"), bImg); f.addRow(self.imageDirLabel)
        f.addRow(self._lbl("mask_dir"), bMask); f.addRow(self.maskDirLabel)
        f.addRow(self._lbl("out_dir"), bOut); f.addRow(self.outDirLabel)
        self.loadBtn = self._btn("load_ds"); self.loadBtn.connect('clicked()', self.onLoadDataset)
        f.addRow(self.loadBtn)
        self.caseCombo = qt.QComboBox()
        self.caseCombo.connect("currentIndexChanged(int)", self.onCaseComboChanged)
        f.addRow(self._lbl("case"), self.caseCombo)
        navBox = qt.QWidget(); navLay = qt.QHBoxLayout(navBox); navLay.setContentsMargins(0, 0, 0, 0)
        self.prevBtn = self._btn("prev"); self.prevBtn.connect('clicked()', self.onPrev)
        self.nextBtn = self._btn("next"); self.nextBtn.connect('clicked()', self.onNext)
        navLay.addWidget(self.prevBtn); navLay.addWidget(self.nextBtn)
        f.addRow(navBox)
        self.pairLabel = qt.QLabel(self.tr("pair_none"))
        self.pairLabel.setStyleSheet("font-weight: bold;")
        f.addRow(self.pairLabel)

        # ---------- 标签 ----------
        f2 = self._sec("sec_label")
        self.trueLabelSpin = qt.QSpinBox()
        self.trueLabelSpin.minimum = 1; self.trueLabelSpin.maximum = 255; self.trueLabelSpin.value = 2
        f2.addRow(self._lbl("true_label"), self.trueLabelSpin)
        self.falseLabelSpin = qt.QSpinBox()
        self.falseLabelSpin.minimum = 1; self.falseLabelSpin.maximum = 255; self.falseLabelSpin.value = 1
        f2.addRow(self._lbl("false_label"), self.falseLabelSpin)

        # ---------- 采样与窗位 ----------
        f3 = self._sec("sec_param")
        self.wwSpin = qt.QDoubleSpinBox()
        self.wwSpin.minimum = 1; self.wwSpin.maximum = 4000; self.wwSpin.value = 600
        f3.addRow(self._lbl("ww"), self.wwSpin)
        self.wlSpin = qt.QDoubleSpinBox()
        self.wlSpin.minimum = -1000; self.wlSpin.maximum = 3000; self.wlSpin.value = 200
        f3.addRow(self._lbl("wl"), self.wlSpin)
        self.stepSpin = qt.QDoubleSpinBox()
        self.stepSpin.minimum = 0.1; self.stepSpin.maximum = 20.0
        self.stepSpin.singleStep = 0.5; self.stepSpin.value = 1.0
        f3.addRow(self._lbl("step"), self.stepSpin)
        self.nSpin = qt.QSpinBox()
        self.nSpin.minimum = 0; self.nSpin.maximum = 100; self.nSpin.value = 5
        f3.addRow(self._lbl("n"), self.nSpin)
        self.fovSpin = qt.QDoubleSpinBox()
        self.fovSpin.minimum = 10; self.fovSpin.maximum = 1e6; self.fovSpin.value = 60
        f3.addRow(self._lbl("fov"), self.fovSpin)
        self.pxSpin = qt.QSpinBox()
        self.pxSpin.minimum = 32; self.pxSpin.maximum = 2147483647; self.pxSpin.value = 256
        f3.addRow(self._lbl("px"), self.pxSpin)
        self.overlayCheck = self._chk("overlay"); self.overlayCheck.checked = True
        f3.addRow(self.overlayCheck)
        self.show3DCheck = self._chk("show3d"); self.show3DCheck.checked = True
        f3.addRow(self.show3DCheck)
        self.annotateCheck = self._chk("annotate"); self.annotateCheck.checked = True
        f3.addRow(self.annotateCheck)

        # ---------- 中心线 / 起止 (可选手动) ----------
        f4 = self._sec("sec_manual")
        self.clManualCheck = self._chk("cl_manual"); self.clManualCheck.checked = False
        f4.addRow(self.clManualCheck)
        self.clFidSelector = self._fidCombo()
        f4.addRow(self._lbl("cl_pts"), self.clFidSelector)
        self.manualCheck = self._chk("dr_manual"); self.manualCheck.checked = False
        f4.addRow(self.manualCheck)
        self.fidSelector = self._fidCombo()
        f4.addRow(self._lbl("dr_pts"), self.fidSelector)

        # ---------- 操作 ----------
        f5 = self._sec("sec_action")
        self.overwriteCheck = self._chk("overwrite"); self.overwriteCheck.checked = False
        f5.addRow(self.overwriteCheck)
        self.showMaskButton = self._btn("show_mask")
        self.showMaskButton.connect('clicked()', self.onShowMask3D)
        self.layout.addWidget(self.showMaskButton)
        self.previewButton = self._btn("preview")
        self.previewButton.connect('clicked()', self.onPreview)
        self.layout.addWidget(self.previewButton)
        self.generateButton = self._btn("generate")
        self.generateButton.setStyleSheet("font-weight: bold; min-height: 28px;")
        self.generateButton.connect('clicked()', self.onGenerate)
        self.layout.addWidget(self.generateButton)
        self.batchButton = self._btn("gen_all")
        self.batchButton.connect('clicked()', self.onGenerateAll)
        self.layout.addWidget(self.batchButton)
        self.statusLabel = qt.QLabel(""); self.statusLabel.setWordWrap(True)
        self.layout.addWidget(self.statusLabel)

        self.layout.addStretch(1)
        self.retranslate()

    # -------- i18n 辅助 --------
    def tr(self, key):
        d = TR.get(self.lang, TR["zh"])
        return d.get(key, TR["zh"].get(key, key))

    def _sec(self, key):
        btn = ctk.ctkCollapsibleButton()
        btn.text = self.tr(key)
        self._reg.append((btn, "text", key))
        self.layout.addWidget(btn)
        return qt.QFormLayout(btn)

    def _lbl(self, key):
        w = qt.QLabel(self.tr(key))
        self._reg.append((w, "text", key))
        return w

    def _btn(self, key):
        w = qt.QPushButton(self.tr(key))
        self._reg.append((w, "text", key))
        return w

    def _chk(self, key):
        w = qt.QCheckBox(self.tr(key))
        self._reg.append((w, "text", key))
        return w

    def _fidCombo(self):
        c = slicer.qMRMLNodeComboBox()
        c.nodeTypes = ["vtkMRMLMarkupsFiducialNode"]
        c.addEnabled = True
        c.removeEnabled = True
        c.renameEnabled = True
        c.noneEnabled = True
        c.setMRMLScene(slicer.mrmlScene)
        return c

    def onLangChanged(self, idx):
        self.lang = "zh" if idx == 0 else "en"
        self.retranslate()

    def retranslate(self):
        for w, kind, key in self._reg:
            try:
                if kind == "text":
                    w.text = self.tr(key)
                elif kind == "tip":
                    w.setToolTip(self.tr(key))
            except Exception:  # noqa
                pass
        self._updatePairLabel()

    # -------- 文件夹选择 --------
    def onPickImageDir(self):
        d = qt.QFileDialog.getExistingDirectory()
        if d:
            self.imageDir = d
            self.imageDirLabel.text = d

    def onPickMaskDir(self):
        d = qt.QFileDialog.getExistingDirectory()
        if d:
            self.maskDir = d
            self.maskDirLabel.text = d

    def onPickOutDir(self):
        d = qt.QFileDialog.getExistingDirectory()
        if d:
            self.saveDir = d
            self.outDirLabel.text = d
            self._updatePairLabel()

    # -------- 数据集导航 --------
    def _buildPairs(self):
        pairs = []
        if not (self.imageDir and os.path.isdir(self.imageDir) and
                self.maskDir and os.path.isdir(self.maskDir)):
            return pairs
        for fn in sorted(os.listdir(self.imageDir)):
            low = fn.lower()
            if low.endswith("_0000.nii.gz"):
                caseID = fn[:-len("_0000.nii.gz")]
            elif low.endswith("_0000.nii"):
                caseID = fn[:-len("_0000.nii")]
            else:
                continue
            imgPath = os.path.join(self.imageDir, fn)
            maskPath = None
            for me in (".nii.gz", ".nii"):
                cand = os.path.join(self.maskDir, caseID + me)
                if os.path.isfile(cand):
                    maskPath = cand
                    break
            if maskPath:
                pairs.append((caseID, imgPath, maskPath))
        return pairs

    def onLoadDataset(self):
        self.pairs = self._buildPairs()
        self.curIndex = 0
        self._refreshCaseCombo()
        if not self.pairs:
            self._updatePairLabel()
            slicer.util.errorDisplay(self.tr("msg_no_pairs"))
            return
        self.loadCurrentPair()

    def _refreshCaseCombo(self):
        """重填案例下拉框 (已生成的加 ✓), 程序性操作不触发加载。"""
        self._navGuard = True
        self.caseCombo.clear()
        for cid, _img, _msk in self.pairs:
            mark = "✓ " if self._isGenerated(cid) else ""
            self.caseCombo.addItem(mark + cid)
        self.caseCombo.currentIndex = self.curIndex if self.pairs else -1
        self._navGuard = False

    def onCaseComboChanged(self, idx):
        if self._navGuard or not self.pairs or idx < 0:
            return
        self.curIndex = idx
        self.loadCurrentPair()

    def _setCase(self, idx):
        self.curIndex = idx
        self._navGuard = True
        self.caseCombo.currentIndex = idx
        self._navGuard = False
        self.loadCurrentPair()

    def onPrev(self):
        if self.pairs and self.curIndex > 0:
            self._setCase(self.curIndex - 1)

    def onNext(self):
        if self.pairs and self.curIndex < len(self.pairs) - 1:
            self._setCase(self.curIndex + 1)

    def _clearLoaded(self):
        """清空整个 scene, 防止上一例的中心线/平面/3D Mask/标记点等残留影响后续操作。"""
        self.curImageNode = None
        self.curLabelNode = None
        self.curMaskNode = None
        try:
            self.logic._textureKeepAlive = []   # 释放贴图保活引用
        except Exception:  # noqa
            pass
        try:
            slicer.mrmlScene.Clear(0)           # 0: 保留单例节点(布局/选择等)
        except TypeError:
            slicer.mrmlScene.Clear()
        except Exception:  # noqa
            pass

    def loadCurrentPair(self):
        if not self.pairs:
            return
        self.curIndex = max(0, min(self.curIndex, len(self.pairs) - 1))
        caseID, imgPath, maskPath = self.pairs[self.curIndex]
        self._clearLoaded()
        self.curImageNode = slicer.util.loadVolume(imgPath)
        # 算法用 LabelMap (值 0/1/2, 真腔=2、假腔=1 由标签值保证, 不依赖段顺序/命名)
        self.curLabelNode = slicer.util.loadLabelVolume(maskPath)
        # 显示/3D 用 Segmentation (从 labelmap 导入)
        self.curMaskNode = slicer.mrmlScene.AddNewNodeByClass(
            "vtkMRMLSegmentationNode", caseID + "_seg")
        slicer.modules.segmentations.logic().ImportLabelmapToSegmentationNode(
            self.curLabelNode, self.curMaskNode)
        try:
            slicer.util.setSliceViewerLayers(background=self.curImageNode, fit=True)
        except Exception:  # noqa
            pass
        self._updatePairLabel()

    def _caseOutputDir(self):
        if not self.pairs:
            return self.saveDir
        return os.path.join(self.saveDir, self.pairs[self.curIndex][0])

    def _isGenerated(self, caseID):
        sd = os.path.join(self.saveDir, caseID, "start")
        try:
            return os.path.isdir(sd) and any(
                fn.lower().endswith(".png") for fn in os.listdir(sd))
        except Exception:  # noqa
            return False

    def _updatePairLabel(self):
        if not self.pairs:
            self.pairLabel.text = self.tr("pair_none")
            return
        caseID = self.pairs[self.curIndex][0]
        gen = self.tr("gen_yes") if self._isGenerated(caseID) else self.tr("gen_no")
        self.pairLabel.text = "%d/%d   %s   [%s]" % (
            self.curIndex + 1, len(self.pairs), caseID, gen)

    def _params(self):
        return dict(
            volumeNode=self.curImageNode,
            labelNode=self.curLabelNode,   # 用 labelmap (值 2=真腔/1=假腔), 保证不认错
            trueLabel=int(self.trueLabelSpin.value),
            falseLabel=int(self.falseLabelSpin.value),
            trueSegId=None,
            falseSegId=None,
            ww=float(self.wwSpin.value),
            wl=float(self.wlSpin.value),
            stepMm=float(self.stepSpin.value),
            n=int(self.nSpin.value),
            fovMm=float(self.fovSpin.value),
            outPx=int(self.pxSpin.value),
            overlay=bool(self.overlayCheck.checked),
            show3D=bool(self.show3DCheck.checked),
            annotate=bool(getattr(self, "annotateCheck", None) and self.annotateCheck.checked),
            manual=bool(self.manualCheck.checked),
            fidNode=self.fidSelector.currentNode(),
            clManual=bool(self.clManualCheck.checked),
            clFidNode=self.clFidSelector.currentNode(),
            saveDir=self._caseOutputDir(),
        )

    def _validate(self, p):
        if not p["volumeNode"] or not p["labelNode"]:
            slicer.util.errorDisplay(self.tr("msg_need_pair"))
            return False
        if not self.saveDir:
            slicer.util.errorDisplay(self.tr("msg_need_out"))
            return False
        if p["labelNode"].IsA("vtkMRMLSegmentationNode"):
            if not p["trueSegId"] or not p["falseSegId"] or p["trueSegId"] == p["falseSegId"]:
                slicer.util.errorDisplay(self.tr("msg_seg_ids"))
                return False
        if p["manual"]:
            fid = p["fidNode"]
            if not fid or fid.GetNumberOfControlPoints() < 2:
                slicer.util.errorDisplay(self.tr("msg_manual_range"))
                return False
            if (fid.GetName() or "").startswith("ADS_"):
                slicer.util.errorDisplay(
                    "「起止标记点」当前选择的是插件内部节点 ADS_Endpoints(自动中心线端点), 等于自动模式。\n"
                    "请新建一个标记点节点, 手动放置 2 个点(第1=起点, 第2=终点)后再生成。")
                return False
        if p["clManual"]:
            cl = p["clFidNode"]
            if not cl or cl.GetNumberOfControlPoints() < 2:
                slicer.util.errorDisplay(self.tr("msg_manual_cl"))
                return False
                return False
        ok, msg = self.logic.checkVMTK()
        if not ok:
            slicer.util.errorDisplay(msg)
            return False
        return True

    def onShowMask3D(self):
        if not self.curMaskNode:
            slicer.util.errorDisplay(self.tr("msg_need_pair"))
            return
        qt.QApplication.setOverrideCursor(qt.Qt.WaitCursor)
        try:
            self.logic.showMask3D(self.curMaskNode)
            lm = slicer.app.layoutManager()
            lm.setLayout(slicer.vtkMRMLLayoutNode.SlicerLayoutFourUpView)
            lm.threeDWidget(0).threeDView().resetFocalPoint()
        except Exception as e:  # noqa
            slicer.util.errorDisplay(self.tr("msg_fail") % str(e))
            import traceback
            traceback.print_exc()
        finally:
            qt.QApplication.restoreOverrideCursor()

    def onPreview(self):
        p = self._params()
        if not self._validate(p):
            return
        qt.QApplication.setOverrideCursor(qt.Qt.WaitCursor)
        try:
            img8, info = self.logic.previewStartSlice(p)
        except Exception as e:  # noqa
            qt.QApplication.restoreOverrideCursor()
            slicer.util.errorDisplay(self.tr("msg_fail") % str(e))
            import traceback
            traceback.print_exc()
            return
        qt.QApplication.restoreOverrideCursor()
        self._showImagePopup(img8, self.tr("preview_title") + info)

    def onGenerate(self):
        p = self._params()
        if not self._validate(p):
            return
        caseID = self.pairs[self.curIndex][0]
        if self._isGenerated(caseID) and not self.overwriteCheck.checked:
            if not slicer.util.confirmYesNoDisplay(self.tr("msg_regen") % caseID):
                return
        qt.QApplication.setOverrideCursor(qt.Qt.WaitCursor)
        try:
            result = self.logic.run(p, progressCb=self._setStatus)
        except Exception as e:  # noqa
            qt.QApplication.restoreOverrideCursor()
            slicer.util.errorDisplay(self.tr("msg_fail") % str(e))
            import traceback
            traceback.print_exc()
            return
        qt.QApplication.restoreOverrideCursor()
        self._updatePairLabel()
        self._refreshCaseCombo()
        slicer.util.infoDisplay(self.tr("msg_done") % (result["count"], p["saveDir"]))

    def onGenerateAll(self):
        if not self.pairs:
            slicer.util.errorDisplay(self.tr("msg_need_pair"))
            return
        if not self.saveDir:
            slicer.util.errorDisplay(self.tr("msg_need_out"))
            return
        ok, msg = self.logic.checkVMTK()
        if not ok:
            slicer.util.errorDisplay(msg)
            return
        # 批量模式固定使用自动锚点: 先明确告知, 避免误以为手动点被采用
        if self.manualCheck.checked or self.clManualCheck.checked:
            if not slicer.util.confirmYesNoDisplay(
                    "批量生成固定使用【自动】中心线与起止点, 手动标记点不会生效。\n"
                    "如需使用手动点, 请对该病例使用「生成当前病例」。\n\n"
                    "仍要继续批量(自动模式)吗?"):
                return
        overwrite = self.overwriteCheck.checked
        total = len(self.pairs)
        done = 0
        failed = []
        qt.QApplication.setOverrideCursor(qt.Qt.WaitCursor)
        for i in range(total):
            self.curIndex = i
            caseID = self.pairs[i][0]
            if self._isGenerated(caseID) and not overwrite:
                continue
            try:
                self.loadCurrentPair()
                p = self._params()
                p["manual"] = False        # 批量用自动模式 (手动标记点是按单例放的)
                p["clManual"] = False
                self.logic.run(p, progressCb=self._setStatus)
                done += 1
            except Exception as e:  # noqa
                failed.append("%s: %s" % (caseID, str(e)))
            slicer.app.processEvents()
        qt.QApplication.restoreOverrideCursor()
        self._updatePairLabel()
        self._refreshCaseCombo()
        out = self.tr("msg_batch_done") % (done, total)
        if failed:
            out += "\n" + self.tr("msg_failed") + "\n" + "\n".join(failed)
        slicer.util.infoDisplay(out)

    def _setStatus(self, text):
        self.statusLabel.text = text
        slicer.app.processEvents()

    def _showImagePopup(self, img8, title):
        img8 = np.ascontiguousarray(img8)
        if img8.ndim == 2:
            h, w = img8.shape
            qimg = qt.QImage(img8.tobytes(), w, h, w, qt.QImage.Format_Grayscale8)
        else:
            h, w, _ = img8.shape
            qimg = qt.QImage(img8.tobytes(), w, h, 3 * w, qt.QImage.Format_RGB888)
        pix = qt.QPixmap.fromImage(qimg)
        dlg = qt.QDialog(slicer.util.mainWindow())
        dlg.setWindowTitle(title)
        lay = qt.QVBoxLayout(dlg)
        lbl = qt.QLabel()
        lbl.setPixmap(pix)
        lay.addWidget(lbl)
        dlg.exec_()


# ==========================================================
# 核心逻辑 (Logic)
# ==========================================================
class AortaDissectionSlicerLogic(ScriptedLoadableModuleLogic):

    def __init__(self):
        ScriptedLoadableModuleLogic.__init__(self)
        # 保活: 防止贴图用的 VTK 管线对象被 Python 回收
        self._textureKeepAlive = []

    # ---------- 依赖检查 ----------
    def checkVMTK(self):
        """返回 (ok, message)。检查 Extract Centerline (SlicerVMTK) 是否可用。"""
        try:
            import ExtractCenterline  # noqa
            return True, ""
        except ImportError:
            msg = (
                "未检测到 VMTK 的 Extract Centerline 模块。\n\n"
                "安装方法:\n"
                "  View > Extensions Manager > Install Extensions, 搜索 'VMTK' (SlicerVMTK), "
                "Install 后重启 Slicer。\n\n"
                "或在 Python Interactor 执行:\n"
                "  em = slicer.app.extensionsManagerModel()\n"
                "  em.interactive = False\n"
                "  em.updateExtensionsMetadataFromServer(True, True)\n"
                "  em.downloadAndInstallExtensionByName('SlicerVMTK', True, True)\n"
                "  slicer.util.restart()"
            )
            return False, msg

    # ---------- 工具: 矩阵 ----------
    @staticmethod
    def _matToNumpy(mat):
        return np.array([[mat.GetElement(r, c) for c in range(4)] for r in range(4)])

    def _ijkToRasNumpy(self, node):
        m = vtk.vtkMatrix4x4()
        node.GetIJKToRASMatrix(m)
        return self._matToNumpy(m)

    # ---------- 0. 统一标签来源 ----------
    def prepareLabelNode(self, p):
        """把输入(Segmentation/LabelMap/普通卷)统一成一个 labelmap 节点 + (真腔值, 假腔值)。

        返回 (labelNode, trueLabel, falseLabel, tempNodes)。
        对 Segmentation: 用 arrayFromSegmentBinaryLabelmap 按所选两个段提取二值,
        重映射为 真腔=2、假腔=1, 写入一个与 CT 同几何的临时 labelmap, 避免段顺序导致的编号错乱。
        """
        node = p["labelNode"]
        if node is not None and node.IsA("vtkMRMLSegmentationNode"):
            vol = p["volumeNode"]
            trueId, falseId = p["trueSegId"], p["falseSegId"]
            trueBin = slicer.util.arrayFromSegmentBinaryLabelmap(node, trueId, vol)
            falseBin = slicer.util.arrayFromSegmentBinaryLabelmap(node, falseId, vol)
            if trueBin is None or falseBin is None:
                raise ValueError("无法从 Segmentation 提取所选分割的二值标签 (检查分割是否在该影像范围内)。")
            combined = np.zeros(trueBin.shape, dtype=np.uint8)
            combined[falseBin > 0] = 1
            combined[trueBin > 0] = 2   # 真腔覆盖重叠区
            lm = slicer.modules.volumes.logic().CreateAndAddLabelVolume(
                slicer.mrmlScene, vol, "ADS_tmpLabel")
            slicer.util.updateVolumeFromArray(lm, combined)
            return lm, 2, 1, [lm]
        # LabelMap 或普通卷: 直接用体素值
        return node, p["trueLabel"], p["falseLabel"], []

    # ---------- 1. 提取中心线 ----------
    @staticmethod
    def _cleanSurface(poly):
        """清理 Marching Cubes 表面, 降低 VMTK 退化三角形 / 线性系统失败概率。"""
        clean = vtk.vtkCleanPolyData()
        clean.SetInputData(poly)
        clean.Update()
        tri = vtk.vtkTriangleFilter()
        tri.SetInputConnection(clean.GetOutputPort())
        tri.PassLinesOff()
        tri.PassVertsOff()
        tri.Update()
        # 只保留最大连通表面, 去掉碎块
        conn = vtk.vtkPolyDataConnectivityFilter()
        conn.SetInputConnection(tri.GetOutputPort())
        conn.SetExtractionModeToLargestRegion()
        conn.Update()
        out = conn.GetOutput()
        if out.GetNumberOfPoints() == 0:
            raise ValueError("管腔表面清理后为空, 无法提取中心线。")
        return out

    @staticmethod
    def _smoothSurface(poly, iterations=20):
        """Windowed-Sinc 平滑: 消除体素阶梯造成的共面/退化三角形,
        这些正是 VMTK 'Unable to factor linear system / degenerate triangles' 的来源。"""
        try:
            sm = vtk.vtkWindowedSincPolyDataFilter()
            sm.SetInputData(poly)
            sm.SetNumberOfIterations(iterations)
            sm.SetPassBand(0.1)
            sm.SetFeatureEdgeSmoothing(False)
            sm.SetBoundarySmoothing(False)
            sm.Update()
            if sm.GetOutput().GetNumberOfPoints() > 0:
                return sm.GetOutput()
        except Exception:
            pass
        return poly

    @staticmethod
    def _snapPointToSurface(surface, ras):
        """把端点吸附到表面最近点, 避免端点落在表面外导致 VMTK 退化下降。"""
        loc = vtk.vtkCellLocator()
        loc.SetDataSet(surface)
        loc.BuildLocator()
        closest = [0.0, 0.0, 0.0]
        cellId = vtk.mutable(0)
        subId = vtk.mutable(0)
        dist2 = vtk.mutable(0.0)
        loc.FindClosestPoint(
            [float(ras[0]), float(ras[1]), float(ras[2])],
            closest, cellId, subId, dist2)
        return np.array(closest, dtype=float)

    def _autoEndpointsFromLargestComponent(self, binArr, ijkToRas):
        """自动端点: 先取最大管腔连通域, 再沿 PCA 主轴两端取点(比纯 S 轴极值更稳)。"""
        try:
            from scipy import ndimage
            labeled, nlab = ndimage.label(binArr)
            if nlab <= 0:
                raise ValueError("管腔连通域为空。")
            sizes = ndimage.sum(binArr, labeled, index=range(1, nlab + 1))
            keep = int(np.argmax(sizes)) + 1
            kji = np.array(np.where(labeled == keep))
        except Exception:
            kji = np.array(np.where(binArr))
            if kji.size == 0:
                raise ValueError("管腔体素为空。")

        sub = self._subsample(kji.shape[1], 12000)
        ijk1 = np.vstack([kji[2][sub], kji[1][sub], kji[0][sub], np.ones(sub.size)])
        ras = (self._matToNumpy(ijkToRas) @ ijk1)[:3].T  # (m,3)
        centered = ras - ras.mean(axis=0)
        _, _, vv = np.linalg.svd(centered, full_matrices=False)
        axis = vv[0]
        proj = centered @ axis
        return [ras[int(np.argmax(proj))], ras[int(np.argmin(proj))]]

    def extractCenterline(self, labelNode, trueLabel, falseLabel=None,
                          samplingDistance=0.5, manualEndpoints=None):
        """从整个主动脉管腔 (真腔∪假腔) 提取中心线, 返回 (curveNode, tempNodes)。

        中心线建在整个管腔上: 受压变细的真腔单独建线容易偏/断, 并集更稳;
        真腔/假腔的区分仍由后续截面与锚点逻辑处理。
        manualEndpoints: 若给定 (>=2 个 RAS 点的列表), 用这些点作为 VMTK 端点;
        否则自动取最大管腔连通域沿 PCA 主轴两端点, 并吸附到表面。
        """
        import ExtractCenterline

        labelArr = slicer.util.arrayFromVolume(labelNode)  # (k,j,i)
        binArr = (labelArr == trueLabel)
        if falseLabel is not None:
            binArr = binArr | (labelArr == falseLabel)
        binArr = binArr.astype(np.uint8)
        if binArr.sum() == 0:
            raise ValueError(
                "分割中找不到管腔标签 (真腔=%s, 假腔=%s)。"
                % (trueLabel, falseLabel))

        # 二值体 -> vtkImageData (IJK, spacing=1)
        dimsKJI = binArr.shape
        imgData = vtk.vtkImageData()
        imgData.SetDimensions(dimsKJI[2], dimsKJI[1], dimsKJI[0])  # i,j,k
        flat = np.ascontiguousarray(binArr.ravel(order="C"))       # i fastest
        vtkArr = numpy_support.numpy_to_vtk(flat, deep=True, array_type=vtk.VTK_UNSIGNED_CHAR)
        imgData.GetPointData().SetScalars(vtkArr)

        # 等值面 (关闭法向/梯度计算以加速大体数据)
        mc = vtk.vtkMarchingCubes()
        mc.SetInputData(imgData)
        mc.ComputeNormalsOff()
        mc.ComputeGradientsOff()
        mc.SetValue(0, 0.5)
        mc.Update()

        # IJK -> RAS
        ijkToRas = vtk.vtkMatrix4x4()
        labelNode.GetIJKToRASMatrix(ijkToRas)
        tf = vtk.vtkTransform()
        tf.SetMatrix(ijkToRas)
        tff = vtk.vtkTransformPolyDataFilter()
        tff.SetTransform(tf)
        tff.SetInputConnection(mc.GetOutputPort())
        tff.Update()
        surface = self._cleanSurface(tff.GetOutput())

        # 端点
        if manualEndpoints is not None and len(manualEndpoints) >= 2:
            endpointList = [np.array([q[0], q[1], q[2]], dtype=float) for q in manualEndpoints]
        else:
            endpointList = self._autoEndpointsFromLargestComponent(binArr, ijkToRas)

        # 端点吸附到表面, 避免 VMTK "Degenerate descent / Target not reached"
        endpointList = [self._snapPointToSurface(surface, q) for q in endpointList]
        if np.linalg.norm(endpointList[0] - endpointList[1]) < 5.0:
            raise ValueError(
                "自动/手动中心线两端点过近 (<5 mm)。请改用手动中心线端点"
                "（主动脉根部 / 远端各放 1 点）。")

        endpoints = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLMarkupsFiducialNode", "ADS_Endpoints")
        for q in endpointList:
            endpoints.AddControlPoint(vtk.vtkVector3d(float(q[0]), float(q[1]), float(q[2])))

        curveNode = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLMarkupsCurveNode", "ADS_Centerline")

        el = ExtractCenterline.ExtractCenterlineLogic()
        # 重试梯度: 平滑+抽稀逐步加强, 并尝试端点反转 (VMTK 下降追踪有方向性)。
        # 体素阶梯面的退化三角形是 "Unable to factor linear system" 的主因, 平滑后通常可解。
        attempts = [
            (20, 8000.0, 2.0, False),
            (40, 4000.0, 4.0, False),
            (20, 8000.0, 2.0, True),
        ]
        centerlinePolyData = None
        lastErr = ""
        for smoothIt, targetPts, decim, reverse in attempts:
            surf = self._smoothSurface(surface, smoothIt)
            pre = el.preprocess(surf, targetPts, decim, False)
            if pre is None or pre.GetNumberOfPoints() == 0:
                lastErr = "VMTK 表面预处理失败"
                continue
            endpoints.RemoveAllControlPoints()
            order = [endpointList[1], endpointList[0]] if reverse else endpointList
            for q in order:
                endpoints.AddControlPoint(vtk.vtkVector3d(float(q[0]), float(q[1]), float(q[2])))
            try:
                centerlinePolyData, _ = el.extractCenterline(pre, endpoints, samplingDistance)
            except Exception as e:  # noqa
                lastErr = str(e)
                centerlinePolyData = None
            if centerlinePolyData is not None and centerlinePolyData.GetNumberOfPoints() >= 3:
                break
            centerlinePolyData = None
        if centerlinePolyData is None or centerlinePolyData.GetNumberOfPoints() < 3:
            raise ValueError(
                "VMTK 未能生成有效中心线（常见日志: Degenerate descent / Target not reached%s）。\n"
                "请勾选「手动指定中心线端点」, 在主动脉根部与远端各放 1 点后重试。"
                % (("；最后错误: " + lastErr) if lastErr else ""))
        el.createCurveTreeFromCenterline(centerlinePolyData, curveNode)

        # 强制显示中心线 (黄线)
        dn = curveNode.GetDisplayNode()
        if dn is None:
            curveNode.CreateDefaultDisplayNodes()
            dn = curveNode.GetDisplayNode()
        if dn:
            dn.SetVisibility(True)
            dn.SetVisibility2D(True)
            dn.SetVisibility3D(True)
            dn.SetSelectedColor(1.0, 1.0, 0.0)
            dn.SetColor(1.0, 1.0, 0.0)
            try:
                dn.SetLineThickness(0.4)
            except Exception:  # noqa
                pass

        return curveNode, [endpoints]

    @staticmethod
    def _subsample(total, target):
        if total <= target:
            return np.arange(total)
        return np.linspace(0, total - 1, target).astype(int)

    # ---------- 弧长表 ----------
    @staticmethod
    def buildArcLength(curveNode):
        cp = curveNode.GetCurvePointsWorld()
        n = cp.GetNumberOfPoints()
        if n < 3:
            raise ValueError("中心线点数过少 (%d)。" % n)
        pts = np.array([cp.GetPoint(i) for i in range(n)])
        seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        s = np.concatenate([[0.0], np.cumsum(seg)])
        return pts, s

    @staticmethod
    def _interpPoint(pts, s, L):
        L = float(np.clip(L, s[0], s[-1]))
        return np.array([np.interp(L, s, pts[:, c]) for c in range(3)])

    def pointAndTangent(self, pts, s, L, windowMm=5.0):
        """返回弧长 L 处的中心线点和切线方向。

        切线用 ±windowMm 窗口内的中心线点做 PCA(主方向)拟合, 抑制局部抖动,
        使相邻切片的法向平滑、不乱跳; 方向统一指向弧长增大方向。
        """
        p = self._interpPoint(pts, s, L)
        lo = max(float(s[0]), L - windowMm)
        hi = min(float(s[-1]), L + windowMm)
        win = pts[(s >= lo) & (s <= hi)]
        if win.shape[0] >= 3:
            _, _, vv = np.linalg.svd(win - win.mean(axis=0), full_matrices=False)
            t = vv[0].astype(float)
            d = self._interpPoint(pts, s, hi) - self._interpPoint(pts, s, lo)
            if np.dot(t, d) < 0:        # 方向与弧长增大方向一致
                t = -t
        else:
            t = self._interpPoint(pts, s, hi) - self._interpPoint(pts, s, lo)

        nrm = np.linalg.norm(t)
        t = t / nrm if nrm > 1e-6 else np.array([0.0, 0.0, 1.0])
        return p, t

    # ---------- 2. 夹层起/终点 ----------
    def findDissectionRange(self, labelNode, trueLabel, falseLabel, pts, s,
                            probeStep=1.0, probeFovMm=80.0, probePx=80,
                            adjacencyMm=8.0, minVox=3, minRun=2):
        """沿中心线逐层判定该截面是否有"夹层"(与本层真腔相邻的假腔)。

        关键: 在每个中心线点的垂直截面里, 先取**包含中心点的真腔连通域**(即本层管腔),
        向外扩张 adjacencyMm, 只统计落在该范围内的假腔像素。这样主动脉弓折返处
        对侧的管腔/假腔不会被误算进来, 避免起止点被撑得过宽。

        假腔第一次出现处 = 起点, 最后一次出现处 = 终点 (过滤掉 < minRun 的孤立噪声段)。
        """
        try:
            from scipy import ndimage
            haveScipy = True
        except ImportError:
            haveScipy = False

        smax_arc = float(s[-1])
        Ls = np.arange(0.0, smax_arc + 1e-6, probeStep)
        px = probeFovMm / probePx
        cx = cy = (probePx - 1) // 2
        dilIter = max(1, int(round(adjacencyMm / px)))
        yy, xx = np.mgrid[0:probePx, 0:probePx]
        distMm = np.hypot(xx - cx, yy - cy) * px        # 无 scipy 时的回退半径图

        hasFalse = np.zeros(len(Ls), dtype=bool)
        for i, L in enumerate(Ls):
            center, t = self.pointAndTangent(pts, s, L)
            u, v = self._inPlaneAxes(t)
            m = np.rint(self.resliceAt(labelNode, center, u, v, t,
                                       probeFovMm, probePx, nearest=True)).astype(int)
            falseM = (m == falseLabel)
            if not falseM.any():
                continue
            if haveScipy:
                trueM = (m == trueLabel)
                if not trueM.any():
                    continue
                lbl, _ = ndimage.label(trueM)
                seed = lbl[cy, cx]
                if seed == 0:        # 中心不在真腔: 取离中心最近的真腔像素所在连通域
                    ys, xs = np.where(trueM)
                    j = int(((xs - cx) ** 2 + (ys - cy) ** 2).argmin())
                    seed = lbl[ys[j], xs[j]]
                region = ndimage.binary_dilation(lbl == seed, iterations=dilIter)
                hasFalse[i] = int((falseM & region).sum()) >= minVox
            else:                    # 回退: 仅看中心附近半径内的假腔
                hasFalse[i] = int((falseM & (distMm <= adjacencyMm + 18.0)).sum()) >= minVox

        if not hasFalse.any():
            raise ValueError("沿中心线未找到与真腔相邻的假腔截面, 无法定位夹层起止点。")

        padded = np.concatenate([[0], hasFalse.astype(int), [0]])
        diff = np.diff(padded)
        starts = np.where(diff == 1)[0]
        ends = np.where(diff == -1)[0]          # exclusive
        runs = [(a, b) for a, b in zip(starts, ends) if b - a >= minRun]
        if not runs:
            runs = list(zip(starts, ends))
        lo = int(runs[0][0])        # 第一次出现 -> 起点
        hi = int(runs[-1][1] - 1)   # 最后一次出现 -> 终点
        return float(Ls[lo]), float(Ls[hi])

    def arcLengthOfRAS(self, pts, s, ras):
        """RAS 点投影到中心线, 返回最近点的弧长。"""
        ras = np.array([ras[0], ras[1], ras[2]], dtype=float)
        d2 = ((pts - ras[None, :]) ** 2).sum(1)
        return float(s[int(d2.argmin())])

    def manualRange(self, fidNode, pts, s):
        """从标记点(第1个=起点, 第2个=终点)取两处弧长。"""
        if fidNode is None or fidNode.GetNumberOfControlPoints() < 2:
            raise ValueError("手动模式需要至少 2 个标记点 (第1个=起点, 第2个=终点)。")
        p0 = fidNode.GetNthControlPointPositionWorld(0)
        p1 = fidNode.GetNthControlPointPositionWorld(1)
        return self.arcLengthOfRAS(pts, s, p0), self.arcLengthOfRAS(pts, s, p1)

    @staticmethod
    def fidPointsWorld(fidNode):
        """取标记点节点所有控制点的 RAS 坐标列表。"""
        out = []
        for i in range(fidNode.GetNumberOfControlPoints()):
            q = fidNode.GetNthControlPointPositionWorld(i)
            out.append([float(q[0]), float(q[1]), float(q[2])])
        return out

    def _manualCenterlineEndpoints(self, p):
        """若启用手动中心线端点且点数>=2, 返回 RAS 端点列表, 否则 None。"""
        if p.get("clManual") and p.get("clFidNode") and \
                p["clFidNode"].GetNumberOfControlPoints() >= 2:
            return self.fidPointsWorld(p["clFidNode"])
        return None

    # ---------- 3. 垂直截面 reslice ----------
    def resliceAt(self, node, center, u, v, t, fovMm, outPx, nearest=False):
        """在 RAS 平面(原点 center, 轴 u,v, 法向 t)上重采样出 outPx×outPx 图像。"""
        sliceToRAS = vtk.vtkMatrix4x4()
        for r in range(3):
            sliceToRAS.SetElement(r, 0, u[r])
            sliceToRAS.SetElement(r, 1, v[r])
            sliceToRAS.SetElement(r, 2, t[r])
            sliceToRAS.SetElement(r, 3, center[r])

        rasToIJK = vtk.vtkMatrix4x4()
        node.GetRASToIJKMatrix(rasToIJK)
        resliceAxes = vtk.vtkMatrix4x4()
        vtk.vtkMatrix4x4.Multiply4x4(rasToIJK, sliceToRAS, resliceAxes)

        px = fovMm / outPx
        half = (outPx - 1) / 2.0
        r = vtk.vtkImageReslice()
        r.SetInputData(node.GetImageData())
        r.SetResliceAxes(resliceAxes)
        if nearest:
            r.SetInterpolationModeToNearestNeighbor()
        else:
            r.SetInterpolationModeToLinear()
        r.SetOutputSpacing(px, px, 1.0)
        r.SetOutputOrigin(-half * px, -half * px, 0.0)
        r.SetOutputExtent(0, outPx - 1, 0, outPx - 1, 0, 0)
        r.SetOutputDimensionality(2)
        r.Update()
        arr = numpy_support.vtk_to_numpy(r.GetOutput().GetPointData().GetScalars())
        return arr.reshape(outPx, outPx).astype(np.float32)

    @staticmethod
    def _inPlaneAxes(t):
        ref = np.array([0.0, 0.0, 1.0]) if abs(t[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u = np.cross(ref, t)
        u /= (np.linalg.norm(u) + 1e-9)
        v = np.cross(t, u)
        v /= (np.linalg.norm(v) + 1e-9)
        return u, v

    @staticmethod
    def windowLevel(img, ww, wl):
        lo, hi = wl - ww / 2.0, wl + ww / 2.0
        out = np.clip(img, lo, hi)
        out = (out - lo) / (hi - lo + 1e-9) * 255.0
        return out.astype(np.uint8)

    @staticmethod
    def _overlay(gray8, maskSlice, trueLabel, falseLabel, thickness=1):
        rgb = np.stack([gray8] * 3, axis=-1).copy()

        def edge(mask):
            # 边界 = 属于 mask 但 4 邻域有非 mask 的像素
            e = mask & ~(np.roll(mask, 1, 0) & np.roll(mask, -1, 0) &
                         np.roll(mask, 1, 1) & np.roll(mask, -1, 1))
            # 膨胀使轮廓线更粗、更清晰
            for _ in range(thickness):
                e = (e | np.roll(e, 1, 0) | np.roll(e, -1, 0) |
                     np.roll(e, 1, 1) | np.roll(e, -1, 1))
            return e

        rgb[edge(maskSlice == trueLabel)] = [0, 255, 0]
        rgb[edge(maskSlice == falseLabel)] = [255, 0, 0]
        return rgb

    def _renderPair(self, p, center, t, labelNode, trueLabel, falseLabel):
        """生成单张截面。返回 (gray8(H,W), overlayRgb(H,W,3)或None, u, v)。

        gray8: 窗宽窗位后的灰度图(纯影像);
        overlayRgb: 把 mask 边界轮廓盖在灰度图上的彩色图(需要 overlay 或 show3D 时才算)。
        """
        u, v = self._inPlaneAxes(t)
        img = self.resliceAt(p["volumeNode"], center, u, v, t, p["fovMm"], p["outPx"])
        gray8 = self.windowLevel(img, p["ww"], p["wl"])
        overlayRgb = None
        if labelNode is not None and (p["overlay"] or p["show3D"]):
            maskImg = self.resliceAt(labelNode, center, u, v, t,
                                     p["fovMm"], p["outPx"], nearest=True)
            overlayRgb = self._overlay(gray8, np.rint(maskImg).astype(int),
                                       trueLabel, falseLabel)
        return gray8, overlayRgb, u, v

    # ---------- 截面形态学测量 ----------
    @staticmethod
    def _lumenMetrics(maskBool, pxmm):
        """截面内单个管腔的 面积/周长/最大径/最小径 (mm, mm2)。返回 dict 或 None。

        max: 凸包点对最大距离; min: 凸包 0.5° 扫描最小投影宽度;
        周长: 边界像素数 x0.95 校正 (回退法)。
        """
        ys, xs = np.nonzero(maskBool)
        if xs.size < 5:
            return None
        try:
            from scipy import ndimage
            from scipy.spatial import ConvexHull
        except ImportError:
            return None
        filled = ndimage.binary_fill_holes(maskBool)
        edge = filled & ~ndimage.binary_erosion(filled)
        peri = float(edge.sum()) * 0.95 * pxmm
        area = float(filled.sum()) * pxmm * pxmm

        pts = np.stack([xs, ys], 1).astype(np.float64)
        try:
            hull = pts[ConvexHull(pts).vertices]
        except Exception:
            hull = pts
        d2 = ((hull[:, None, :] - hull[None, :, :]) ** 2).sum(-1)
        i, j = np.unravel_index(np.argmax(d2), d2.shape)
        max_mm = float(np.sqrt(d2[i, j])) * pxmm
        p1, p2 = hull[i], hull[j]

        best_w, best_n = None, None
        for deg in np.arange(0.0, 180.0, 0.5):
            th = np.deg2rad(deg)
            nv = np.array([np.cos(th), np.sin(th)])
            proj = hull @ nv
            w = float(proj.max() - proj.min())
            if best_w is None or w < best_w:
                best_w, best_n = w, nv
        min_mm = float(best_w) * pxmm

        # 最小径线段: 沿最小宽度方向, 在 mask 内取真实弦(长度最接近 best_w 且 >= 0.85x),
        # 保证线段落在管腔内而不是悬在质心外。
        q1, q2 = AortaDissectionSlicerLogic._minChord(maskBool, best_n, float(best_w))
        return dict(area_mm2=area, peri_mm=peri, max_mm=max_mm, min_mm=min_mm,
                    max_p1=p1, max_p2=p2, min_p1=q1, min_p2=q2)

    @staticmethod
    def _minChord(maskBool, d, best_w_px):
        """沿方向 d 在 mask 内找一条真实弦, 长度最接近 best_w_px。"""
        d = np.asarray(d, dtype=float)
        d = d / (np.linalg.norm(d) + 1e-9)
        q = np.array([-d[1], d[0]])
        H, W = maskBool.shape
        ys, xs = np.nonzero(maskBool)
        pts = np.stack([xs, ys], 1).astype(np.float64)
        c = pts.mean(0)
        proj_q = (pts - c) @ q
        lo, hi = float(proj_q.min()), float(proj_q.max())
        reach = int(np.hypot(H, W)) + 2
        rr = np.arange(-reach, reach + 1, 1.0)
        best = None  # (|L-best_w|, p1, p2)
        for off in np.linspace(lo, hi, 240):
            base = c + q * off
            xc = (base[0] + d[0] * rr).astype(int)
            yc = (base[1] + d[1] * rr).astype(int)
            ok = (xc >= 0) & (xc < W) & (yc >= 0) & (yc < H)
            inside = np.zeros(len(rr), bool)
            inside[ok] = maskBool[yc[ok], xc[ok]]
            runs = []
            s = None
            for i, v in enumerate(inside):
                if v and s is None:
                    s = i
                if (not v) and s is not None:
                    runs.append((s, i - 1))
                    s = None
            if s is not None:
                runs.append((s, len(inside) - 1))
            for r0, r1 in runs:
                L = r1 - r0
                if L < 0.85 * best_w_px:
                    continue
                key = abs(L - best_w_px)
                if best is None or key < best[0]:
                    best = (key, base + d * rr[r0], base + d * rr[r1])
        if best is None:
            return c - d * best_w_px / 2.0, c + d * best_w_px / 2.0
        return best[1], best[2]

    @staticmethod
    def _drawMeters(rgbArr, meas, key, color):
        """在截面 RGB 图上画一个管腔的径线 (当前未启用: 输出图保持纯净, 数值见 manifest)。"""
        m = meas.get(key)
        if not m:
            return rgbArr
        im = Image.fromarray(rgbArr)
        dr = ImageDraw.Draw(im)
        H = rgbArr.shape[0]
        lw = max(6, H // 170)
        m1, m2 = m["max_p1"], m["max_p2"]
        dr.line([tuple(m1), tuple(m2)], fill=color, width=lw)
        for p in (m1, m2):
            r = max(6, H // 130)
            dr.ellipse([p[0] - r, p[1] - r, p[0] + r, p[1] + r], fill=color)
        q1, q2 = m["min_p1"], m["min_p2"]
        for k in range(0, 20, 2):
            a = q1 + (q2 - q1) * (k / 20.0)
            b = q1 + (q2 - q1) * ((k + 1) / 20.0)
            dr.line([tuple(a), tuple(b)], fill=color, width=max(4, lw - 3))
        return np.array(im)

    def _sectionMetrics(self, labelNode, trueLabel, falseLabel, center, u, v, t, fovMm, outPx):
        """重采样截面 mask 并返回 {TL:dict|None, FL:dict|None} 与 pxmm。"""
        maskImg = self.resliceAt(labelNode, center, u, v, t, fovMm, outPx, nearest=True)
        mm = np.rint(maskImg).astype(int)
        pxmm = fovMm / outPx
        return {
            "TL": self._lumenMetrics(mm == trueLabel, pxmm),
            "FL": self._lumenMetrics(mm == falseLabel, pxmm),
        }, pxmm

    # ---------- 3D 平面可视化 ----------
    @staticmethod
    def _imageToVtkRGB(arr):
        """numpy (H,W,3) uint8 -> vtkImageData (RGB)。"""
        h, w = arr.shape[0], arr.shape[1]
        flat = np.ascontiguousarray(arr.reshape(h * w, 3).astype(np.uint8))
        vtkArr = numpy_support.numpy_to_vtk(flat, deep=True, array_type=vtk.VTK_UNSIGNED_CHAR)
        img = vtk.vtkImageData()
        img.SetDimensions(w, h, 1)
        img.GetPointData().SetScalars(vtkArr)
        return img

    def clearPreviousVisualization(self):
        """删除上一次运行留下的中心线 / 截面平面 / 文件夹, 避免场景堆积。"""
        self._textureKeepAlive = []
        for nd in list(slicer.util.getNodes("ADS_*").values()):
            slicer.mrmlScene.RemoveNode(nd)
        shNode = slicer.mrmlScene.GetSubjectHierarchyNode()
        if shNode:
            folders = vtk.vtkIdList()
            shNode.GetItemChildren(shNode.GetSceneItemID(), folders, True)
            for i in range(folders.GetNumberOfIds()):
                item = folders.GetId(i)
                if shNode.GetItemName(item) == "ADS_Planes":
                    shNode.RemoveItem(item)

    def createPlanesFolder(self):
        shNode = slicer.mrmlScene.GetSubjectHierarchyNode()
        return shNode.CreateFolderItem(shNode.GetSceneItemID(), "ADS_Planes")

    def showMask3D(self, maskNode):
        """在 3D 视图显示 mask。

        Segmentation: 直接生成闭合表面表示;
        LabelMap: 先导入到一个临时 Segmentation 再生成表面。
        """
        if maskNode is None:
            return None
        if maskNode.IsA("vtkMRMLSegmentationNode"):
            maskNode.CreateClosedSurfaceRepresentation()
            maskNode.GetDisplayNode().SetVisibility3D(True)
            return maskNode
        # LabelMap -> 临时 Segmentation
        for nd in list(slicer.util.getNodes("ADS_MaskView*").values()):
            slicer.mrmlScene.RemoveNode(nd)
        segNode = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLSegmentationNode", "ADS_MaskView")
        slicer.modules.segmentations.logic().ImportLabelmapToSegmentationNode(maskNode, segNode)
        segNode.CreateClosedSurfaceRepresentation()
        return segNode

    def addPlaneModel(self, center, u, v, fovMm, texRgb, name, color, folderItem):
        """在 RAS 中以 center 为心、u/v 为面内轴、边长 fovMm 生成一块平面模型, 并把 texRgb 贴上去。"""
        half = fovMm / 2.0
        o = center - half * u - half * v
        p1 = o + fovMm * u
        p2 = o + fovMm * v
        src = vtk.vtkPlaneSource()
        src.SetOrigin(float(o[0]), float(o[1]), float(o[2]))
        src.SetPoint1(float(p1[0]), float(p1[1]), float(p1[2]))
        src.SetPoint2(float(p2[0]), float(p2[1]), float(p2[2]))
        src.SetResolution(1, 1)
        src.Update()

        model = slicer.mrmlScene.AddNewNodeByClass("vtkMRMLModelNode", name)
        model.SetAndObservePolyData(src.GetOutput())
        model.CreateDefaultDisplayNodes()
        dn = model.GetDisplayNode()
        dn.SetBackfaceCulling(0)
        dn.SetLighting(False)
        dn.SetSelectable(False)

        textured = False
        if texRgb is not None:
            try:
                texImg = self._imageToVtkRGB(texRgb)
                producer = vtk.vtkTrivialProducer()
                producer.SetOutput(texImg)
                flip = vtk.vtkImageFlip()      # 纹理 v 轴与图像行方向相反, 翻转一下
                flip.SetFilteredAxis(1)
                flip.SetInputConnection(producer.GetOutputPort())
                flip.Update()
                dn.SetTextureImageDataConnection(flip.GetOutputPort())
                self._textureKeepAlive.append((producer, flip, texImg))
                textured = True
            except Exception:  # noqa
                pass

        if textured:
            dn.SetColor(1.0, 1.0, 1.0)   # 白底, 纹理按真实色显示
            dn.SetOpacity(1.0)
        else:
            dn.SetColor(*color)          # 无纹理时用 起点/终点 颜色区分
            dn.SetOpacity(0.5)

        shNode = slicer.mrmlScene.GetSubjectHierarchyNode()
        shNode.SetItemParent(shNode.GetItemByDataNode(model), folderItem)
        return model

    # ---------- 预览 ----------
    def previewStartSlice(self, p):
        tempNodes = []
        try:
            labelNode, trueLabel, falseLabel, lblTemps = self.prepareLabelNode(p)
            tempNodes.extend(lblTemps)
            curveNode, cNodes = self.extractCenterline(
                labelNode, trueLabel, falseLabel,
                manualEndpoints=self._manualCenterlineEndpoints(p))
            tempNodes.extend(cNodes)
            tempNodes.append(curveNode)   # 预览不保留中心线
            pts, s = self.buildArcLength(curveNode)
            if p["manual"]:
                sStart, _ = self.manualRange(p["fidNode"], pts, s)
            else:
                sStart, _ = self.findDissectionRange(labelNode, trueLabel, falseLabel, pts, s)
            center, t = self.pointAndTangent(pts, s, sStart)
            gray8, overlayRgb, _, _ = self._renderPair(p, center, t, labelNode, trueLabel, falseLabel)
            img8 = overlayRgb if overlayRgb is not None else gray8
            info = "WW=%.0f WL=%.0f  起点弧长=%.1fmm" % (p["ww"], p["wl"], sStart)
            return img8, info
        finally:
            for nd in tempNodes:
                slicer.mrmlScene.RemoveNode(nd)

    # ---------- 4. 完整流程 ----------
    def run(self, p, progressCb=None):
        def report(msg):
            if progressCb:
                progressCb(msg)

        if not os.path.exists(p["saveDir"]):
            os.makedirs(p["saveDir"])

        tempNodes = []
        try:
            self.clearPreviousVisualization()   # 清掉上次的中心线/平面

            report("正在准备标签...")
            labelNode, trueLabel, falseLabel, lblTemps = self.prepareLabelNode(p)
            tempNodes.extend(lblTemps)

            report("正在提取中心线 (VMTK)...")
            curveNode, cNodes = self.extractCenterline(
                labelNode, trueLabel, falseLabel,
                manualEndpoints=self._manualCenterlineEndpoints(p))
            tempNodes.extend(cNodes)             # curveNode 保留用于 3D 显示
            pts, s = self.buildArcLength(curveNode)
            if curveNode.GetDisplayNode():
                curveNode.GetDisplayNode().SetSelectedColor(1.0, 1.0, 0.0)

            if p["manual"]:
                report("使用手动标记点定位起止...")
                sStart, sEnd = self.manualRange(p["fidNode"], pts, s)
                anchorMode = "manual"
            else:
                report("正在定位夹层起止点 (沿中心线扫描与真腔相邻的假腔)...")
                sStart, sEnd = self.findDissectionRange(labelNode, trueLabel, falseLabel, pts, s)
                anchorMode = "auto"
            report("锚点模式: %s (start=%.1f mm, end=%.1f mm, 跨度=%.1f mm)"
                   % (anchorMode, sStart, sEnd, abs(sEnd - sStart)))

            # 若起止点塌缩到同一处, 后续 start/end 截面会几乎相同, 直接报错提示
            spanMm = abs(float(sEnd) - float(sStart))
            if spanMm < max(2.0 * float(p["stepMm"]), 5.0):
                raise ValueError(
                    "夹层起止点过近 (跨度 %.1f mm)。常见原因: 中心线不完整/假腔扫描失败。\n"
                    "请: 1) 勾选「手动指定中心线端点」重提中心线; "
                    "2) 或勾选「手动指定夹层起止点」放 2 点后重试。"
                    % spanMm)

            folderItem = self.createPlanesFolder() if p["show3D"] else None
            anchors = [("start", sStart, (0.2, 0.9, 0.4)),
                       ("end", sEnd, (1.0, 0.6, 0.1))]
            n = p["n"]
            step = p["stepMm"]
            manifest = [["anchor", "index", "offset_mm", "ras_x", "ras_y", "ras_z", "WW", "WL",
                         "TL_area_mm2", "TL_peri_mm", "TL_max_mm", "TL_min_mm",
                         "FL_area_mm2", "FL_peri_mm", "FL_max_mm", "FL_min_mm", "mode"]]
            total = 0

            for name, sAnchor, color in anchors:
                subDir = os.path.join(p["saveDir"], name)
                if not os.path.exists(subDir):
                    os.makedirs(subDir)
                offsets = [(k - n) * step for k in range(2 * n + 1)]  # 近端->远端
                for idx, off in enumerate(offsets):
                    report("导出 %s %d/%d ..." % (name, idx + 1, len(offsets)))
                    L = sAnchor + off
                    center, t = self.pointAndTangent(pts, s, L)
                    gray8, overlayRgb, u, v = self._renderPair(
                        p, center, t, labelNode, trueLabel, falseLabel)

                    # 形态学测量 (面积/周长/最大最小径), 仅写入 manifest, 不在图上画线/文字
                    meas, _pxmm = self._sectionMetrics(
                        labelNode, trueLabel, falseLabel, center, u, v, t,
                        p["fovMm"], p["outPx"])

                    Image.fromarray(gray8).save(os.path.join(subDir, "%02d.png" % idx))
                    if p["overlay"] and overlayRgb is not None:
                        Image.fromarray(overlayRgb).save(
                            os.path.join(subDir, "%02d_overlay.png" % idx))

                    def _num(d, k):
                        return "%.1f" % d[k] if d else ""

                    manifest.append(
                        [name, idx, "%.2f" % off,
                         "%.2f" % center[0], "%.2f" % center[1], "%.2f" % center[2],
                         "%.0f" % p["ww"], "%.0f" % p["wl"],
                         "%.0f" % meas["TL"]["area_mm2"] if meas["TL"] else "",
                         _num(meas["TL"], "peri_mm"), _num(meas["TL"], "max_mm"), _num(meas["TL"], "min_mm"),
                         "%.0f" % meas["FL"]["area_mm2"] if meas["FL"] else "",
                         _num(meas["FL"], "peri_mm"), _num(meas["FL"], "max_mm"), _num(meas["FL"], "min_mm"),
                         anchorMode])

                    if p["show3D"]:
                        texRgb = overlayRgb if overlayRgb is not None else np.stack([gray8] * 3, -1)
                        self.addPlaneModel(center, u, v, p["fovMm"], texRgb,
                                           "ADS_Plane_%s_%02d" % (name, idx), color, folderItem)

                    total += 1

            with open(os.path.join(p["saveDir"], "manifest.csv"), "w", newline="") as f:
                csv.writer(f).writerows(manifest)

            if p["show3D"]:
                try:
                    lm = slicer.app.layoutManager()
                    lm.setLayout(slicer.vtkMRMLLayoutNode.SlicerLayoutFourUpView)
                    lm.threeDWidget(0).threeDView().resetFocalPoint()
                except Exception:  # noqa
                    pass

            report("完成, 共 %d 张。" % total)
            return {"count": total, "sStart": sStart, "sEnd": sEnd}
        finally:
            for nd in tempNodes:
                slicer.mrmlScene.RemoveNode(nd)


# ==========================================================
# 测试 (可选, 在 Slicer 内 Reload and Test)
# ==========================================================
class AortaDissectionSlicerTest(ScriptedLoadableModuleTest):
    def runTest(self):
        self.delayDisplay("无内置自动测试: 请加载 SYQ 数据手动验证。")
