# Aortic Dissection Cross-Section Extraction

**Jue Wang Research Group, The First Affiliated Hospital of Wenzhou Medical University**

A scripted module for 3D Slicer for centerline-based cross-sectional sampling of aortic dissection CTA and corresponding lumen segmentations.

[中文版使用手册](使用说明.md)

## 1. Overview

The module processes paired computed tomography angiography (CTA) volumes and true-lumen (TL) and false-lumen (FL) label maps. It extracts a centerline from the union of the two lumen labels and identifies two anchors representing the extent of the FL along that centerline. Both centerline endpoints and sampling anchors can also be selected manually for an individual case. Cross-sections are sampled perpendicular to the local centerline tangent and exported as grayscale PNG images, optional contour overlays and a geometric measurement table. The FL extent anchors are sampling landmarks, rather than anatomical entry or re-entry tear annotations.

## 2. Installation

Use 3D Slicer 5.8.1 as the reference environment on a supported desktop operating system (Windows, Linux or macOS), with a compatible SlicerVMTK build. Install the SlicerVMTK extension in **View > Extensions Manager** by searching for VMTK, installing the extension and restarting Slicer. The module runs in Slicer's Python environment and uses VTK, NumPy and Pillow, with SciPy for geometric measurements. Pillow is installed automatically if absent. If SciPy is absent, install it in Slicer's Python Console:

```python
slicer.util.pip_install("scipy")
```

Download or clone this repository. Open **Edit > Application Settings > Modules**, add the repository's `AortaDissectionSlicer` directory to **Additional module paths**, and restart Slicer. Select **Medical Computing > Aortic Dissection Cross-Section Extraction** in the module menu. The **Language** menu switches between Chinese and English.

## 3. Input data

Prepare separate folders containing spatially aligned CTA volumes and integer-valued segmentation masks in NIfTI format (.nii or .nii.gz).

```text
images/
  CASE_001_0000.nii.gz
  CASE_002_0000.nii.gz
masks/
  CASE_001.nii.gz
  CASE_002.nii.gz
```

The image filename must end in `_0000.nii.gz` or `_0000.nii`. The corresponding mask has the same case identifier without `_0000`. The case list includes matched image–mask pairs. Use a unique identifier per case and confirm that all intended pairs are listed after loading.

Default mask values are background = 0, FL = 1 and TL = 2. The two lumen values can be adjusted in the interface. Ensure that the image and mask correspond to the same anatomy and physical coordinate system. The module loads the mask as a label map for computation and as a segmentation for visualization.

## 4. Sampling parameters

| Setting | Default | Definition |
| --- | --- | --- |
| True-lumen label / False-lumen label | 2 / 1 | Integer label values in the mask |
| Window Width (WW) / Window Level (WL) | 600 / 200 HU | Common CTA display window |
| Step (mm) | 1.0 | Arc-length sampling interval |
| Slices per side n | 5 | Number of sections on each side of an anchor |
| Section FOV (mm) | 60 | Side length of the square section |
| Resolution (px) | 256 | Number of pixels along each side |
| Export contour overlay | On | Green TL and red FL contours |
| 3D plane visualization | On | Textured section planes and centerline in Slicer |
| Measure & annotate area/perimeter/diameters | On | Geometric measurements are exported to the CSV table; keep this setting enabled |
| Manual centerline endpoints | Off | User-selected centerline endpoints |
| Manual dissection range | Off | User-selected sampling anchors |
| Overwrite if already generated | Off | Regenerate existing case outputs |

Each anchor has 2n+1 sections at requested offsets from −n × step to +n × step, including the anchor itself. The default configuration requests 11 sections per anchor and 22 per case. The in-plane pixel spacing is FOV divided by resolution (0.234375 mm with the default settings). Use consistent settings for a common analysis protocol.

## 5. Single-case workflow

1. Select **Image folder**, **Mask folder** and **Output folder** (default: `~/AortaDissection_PNG`).
2. Click **Load dataset** and choose a case using the case list or **Prev/Next**.
3. Confirm the label values. Use **Show mask in 3D** to inspect the segmentation.
4. Set the sampling interval, number of sections, FOV, resolution and display window.
5. Click **Preview start section** to inspect the anchor section and adjust the display window.
6. Click **Generate current case**. On completion, the module reports the number of sampled sections and output location.
7. Inspect the exported images, contour overlays and CSV table. When 3D visualization is enabled, inspect the centerline and section planes in Slicer.

Save unrelated scene contents before switching cases; the module loads each case into a cleared scene.

## 6. Manual sampling

For a user-defined centerline, enable **Manual centerline endpoints**, create or select a dedicated Markups fiducial node and place exactly two points in the image or 3D view, in proximal-to-distal order.

For user-defined sampling anchors, enable **Manual dissection range**, create or select a separate Markups fiducial node and place exactly two points, start first and end second. The points are mapped to the nearest sampled centerline positions.

Either option can be used independently or together. Select the corresponding fiducial node before previewing or generating. Use **Generate current case** to apply manual settings. Define anchors with sufficient centerline length on both sides to accommodate the requested sampling offsets. Check their anatomical locations in the source images and 3D view.

## 7. Batch workflow

After confirming the parameter settings on an individual case, select **Generate all (auto mode)** to process all matched cases. Batch processing uses automatic centerline endpoints and automatic sampling anchors. Existing generated cases are skipped unless **Overwrite if already generated** is enabled. The completion dialog reports the number of successful cases and lists any unsuccessful cases with their messages. For a new parameter configuration, use a separate output folder to keep results organized.

## 8. Output files

With the default sampling parameters, the output structure is:

```text
<output folder>/
  CASE_001/
    start/
      00.png ... 10.png
      00_overlay.png ... 10_overlay.png
    end/
      00.png ... 10.png
      00_overlay.png ... 10_overlay.png
    manifest.csv
```

The PNG files are 8-bit windowed CTA sections. Overlay files are produced when enabled. Index n denotes the anchor section (05 with the default settings); indices increase with the requested centerline arc-length offset. The start and end directories correspond to the two sampling anchors.

The CSV table contains one row per sampled section, with the following fields:

| Field | Definition |
| --- | --- |
| anchor | start or end |
| index | Section index, 0 to 2n |
| offset_mm | Requested signed arc-length offset from the anchor, in mm |
| ras_x, ras_y, ras_z | Sample center in Slicer RAS (right, anterior, superior) world coordinates, in mm |
| WW, WL | Window width and level |
| TL_area_mm2, FL_area_mm2 | TL and FL area estimates, in mm² |
| TL_peri_mm, FL_peri_mm | TL and FL perimeter estimates, in mm |
| TL_max_mm, FL_max_mm | Maximum convex-hull point-to-point diameter, in mm |
| TL_min_mm, FL_min_mm | Minimum convex-hull projection width, in mm |
| mode | Anchor selection mode: auto or manual |

Offsets and coordinates are recorded to two decimal places; areas to integer values; perimeters and diameters to one decimal place. Empty measurement cells indicate that no measurement was returned for the corresponding label. Geometric measurements are recorded in the CSV rather than drawn on the PNG files. With 3D visualization enabled, the generated planes are grouped under `ADS_Planes`.

## 9. Computational workflow

- **Centerline:** The union of TL and FL labels is converted to a surface using Marching Cubes. Automatic endpoints are derived from the principal axis of the largest connected lumen component and mapped to the surface. SlicerVMTK extracts the centerline using a 0.5 mm sampling interval, with alternative preprocessing configurations for retries.
- **Automatic anchors:** The module examines perpendicular sections at 1 mm intervals using an 80 mm FOV and 80 pixels per side. The SciPy-based method uses the TL connected component at or nearest to the section center, expands its neighborhood by approximately 8 mm and checks for at least three FL pixels within that neighborhood. Detected runs shorter than two probe positions are excluded when longer runs are present; otherwise all detected runs are retained. The first and last retained FL positions define the anchors. When SciPy is unavailable, FL detection uses a 26 mm radial neighborhood.
- **Section orientation and resampling:** The local tangent is estimated by principal component analysis of centerline points within a ±5 mm window. CTA intensities are resampled using linear interpolation and label maps using nearest-neighbor interpolation. The centerline and section coordinates are expressed in Slicer RAS space.
- **Display mapping:** Intensities within [WL − WW/2, WL + WW/2] are mapped linearly to 0–255, with values outside the window clipped. PNG files represent windowed display intensities; use the original CTA volumes for quantitative HU measurements.
- **Geometric measurements:** Area is estimated from hole-filled label masks and pixel area. Perimeter is estimated from boundary pixel counts multiplied by 0.95 and the pixel spacing. Maximum diameter is the largest pairwise distance on the convex hull of label pixels; minimum diameter is the minimum projection width sampled at 0.5° intervals. These calculations use the resampled label sections and SciPy.

## 10. Result inspection and operation notes

Confirm image–mask alignment, label values, centerline trajectory, anatomical anchor locations and section coverage. Check that the contour colors correspond to the intended labels and inspect the CSV entries alongside the source data. Retain the input case identifiers, sampling settings, software environment and repository revision for reproducibility.

If the module reports that VMTK is unavailable, install SlicerVMTK and restart Slicer. If no pairs are listed, verify the folder paths and filename convention. If centerline extraction or anchor selection requires user input, use the manual options described in Section 6. To regenerate an existing case, enable the overwrite option or choose a new output folder.

## 11. Repository structure and dependencies

- `AortaDissectionSlicer/AortaDissectionSlicer.py` — scripted module source.
- `README.md` — English user manual.
- `使用说明.md` — Chinese user manual.

The module is intended for research image analysis. The module uses [3D Slicer](https://www.slicer.org/), [SlicerVMTK](https://github.com/vmtk/SlicerExtension-VMTK), VTK, NumPy, Pillow and SciPy.

**Research group:** Jue Wang Research Group, The First Affiliated Hospital of Wenzhou Medical University
