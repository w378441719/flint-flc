# FLINT

FLINT (Functional Lung Integrated Contouring Toolkit) is a Windows desktop tool for
radiation therapy departments that generates **functional lung contours** from
4DCT deformable image registration (DIR) data.

It runs as a Varian **Eclipse Scripting API (ESAPI)** plugin and works in two
steps:

1. **Data preparation**: connect to Eclipse, locate the 0% (end-inspiration)
   and 50% (end-expiration) phases of a 4DCT, and retrieve their CT series and
   structure sets from the Varian DICOM DB Daemon via DICOM C-FIND / C-MOVE.
   Three DIR-engine branches are supported:
   - **Velocity AI**: export both phases for manual DIR in Velocity and BDF
     export (the original workflow).
   - **Eclipse DIR**: *Prepare Exp reference* builds an **ExpRef**
     series (new Series/SOP/Frame-of-Reference UIDs, uniform target slice
     thickness, world geometry unchanged), pushes it back to Eclipse via
     C-STORE and verifies it with C-FIND, so a rigid + deformable
     registration to the inspiration series can be run inside Eclipse and
     exported as a DICOM DR object.
   - **Plastimatch (local)**: *Run Registration* exports both
     phases, then runs the open-source Plastimatch B-spline DIR locally
     (six-stage schedule, MSE/LBFGSB, lung fixed_roi, lambda = 1). The registration is
     limited to the lung ROI rasterized from the reference RTSTRUCT (the full
     field is registered when no lung RTSTRUCT is available); the stage
     preset, regularization lambda and plastimatch.exe path are exposed in
     the UI. The run produces
     `<output>/<patient>/Plastimatch/vf.mha` (plus `register_cmd.txt`,
     `roi.mha` and a `plastimatch_run.json` manifest) and enters `vf.mha`
     as the DVF file for Step 2. Requires Plastimatch (tested with 1.9.0)
     installed (probed at
     `C:\Program Files\Plastimatch\bin\plastimatch.exe` and
     `C:\Program Files (x86)\Plastimatch\bin\plastimatch.exe`, or set in the
     UI); DICOM is staged through an ASCII temp directory because
     plastimatch cannot read non-ASCII (e.g. Chinese) paths.
2. **FLINT & Import**: parse the **DVF** file (Velocity BDF, DICOM
   DR **or** Plastimatch vf `.mha`, auto-detected), compute the ventilation
   map with a selectable metric (**Jacobian**, **HU (density,
   Guerrero/Yamamoto with lung mass correction)**, or **both**, which adds
   the PET-free rho(Jac, HU) consistency QC), derive ventilation-weighted
   lung sub-volumes, and write a DICOM RTSTRUCT that can be pushed back to
   Eclipse via C-STORE. Every run also writes a `manifest.json`
   reproducibility record.

The analysis core is engine-agnostic: BDF, DR and the Plastimatch vf `.mha`
are DVF carrier formats consumed by adapters (`BdfParser` / `DrParser` /
`VfMhaParser`); the DR adapter applies the
embedded pre-deformation rigid matrix, rejects non-identity post matrices, and
resamples the determinant from the cropped DR grid onto the original
expiration CT grid through DICOM world coordinates. The Plastimatch
adapter uses the same target->source semantics as BDF (mm, LPS origin taken
from the MHA header).

All processing is self-contained in a single .NET Framework executable; no
Python runtime is required.

## How it works

The ventilation surrogate is the **Jacobian determinant** of the deforming
registration. A voxel with `det(J) > 1` has expanded between the reference and
moving phase, which corresponds to local inhalation; `det(J) < 1` corresponds
to local exhalation. Lung voxels are classified into three functional tiers by
percentile thresholds of `det(J) - 1`:

| Structure               | Definition                  |
| ----------------------- | --------------------------- |
| `FunctionalLung_High`   | ventilation >= upper percentile |
| `FunctionalLung_Intermediate` | between the percentiles     |
| `FunctionalLung_Low`    | ventilation <= lower percentile |

The pipeline steps are:

1. Read the reference (50% phase) CT series and, when available, the
   associated lung/GTV contours from an RTSTRUCT.
2. Parse the DVF (vectors in mm): a Velocity BDF, a DICOM Deformable Spatial
   Registration (DR) object exported by Eclipse DIR, or a Plastimatch
   `vf.mha` / `.mhd`. The format is detected from the file content.
3. Smooth each DVF component with a 3D Gaussian filter.
4. Compute `det(J) = det(I + du/dx)` with central differences.
5. Align `det(J)` from the DVF grid to the CT grid (trilinear resampling;
   DR grids have their own origin, so the resampling goes through DICOM
   world coordinates).
6. Build the functional lung masks (optionally excluding the GTV region).
7. Write `jacobian.nii.gz`, `ventilation.nii.gz`, and
   `functional_lung_for_eclipse.rtstruct.dcm`.
8. Compute **DIR QA** statistics from `det(J)`: folding (`detJ < 0`),
   contraction (`0 <= detJ < 1`), identity (`detJ == 1`), expansion
   (`detJ > 1`), and non-finite values, reported for the whole image and the
   lung region. The UI shows a warning when folding or non-finite values occur
   inside the lungs.

With the **HU (density) metric** the inspiration CT is deformed into the
expiration frame with the same smoothed DVF, and both CT phases are
pre-smoothed with an isotropic Gaussian (default variance 1.5 mm^2). The HU
ventilation map is

```
V_HU(x) = [HU_ex(x) - HU*_in(x + u(x))] / [HU*_in(x + u(x)) + 1000]
HU*_in  = f * (HU_in + 1000) - 1000
f       = sum_lung(HU_ex + 1000) / sum_lung(HU_in + 1000)
```

where `HU_in` is the inspiration CT deformed into the expiration frame and
`f` is the global lung mass correction (Guerrero/Simon in the form of
Yamamoto 2011). `V_HU` is classified with the same percentile tiers into
`FunctionalLung_HU_High`, `FunctionalLung_HU_Intermediate` and
`FunctionalLung_HU_Low`, and written as `hu_ventilation.nii.gz` and
`functional_lung_hu_for_eclipse.rtstruct.dcm`. With metric `both`, the
Spearman rank correlation rho(Jac, HU) between `det(J) - 1` and `V_HU`
inside the lung is reported as a consistency check that needs no PET.

## Requirements

- Windows 10/11 x64
- [.NET SDK](https://dotnet.microsoft.com/download) (for building; the app
  targets .NET Framework 4.6.1)
- Varian Eclipse with the **Eclipse Scripting API (ESAPI)** installed and the
  ESAPI DLLs under `C:\esapi\API\`
- Varian **DICOM DB Daemon** running on the Aria/Eclipse workstation
- [Plastimatch](https://plastimatch.org/) (optional; only the
  Plastimatch engine branch needs it, tested with 1.9.0)

The app is a standalone ESAPI executable: it launches outside Eclipse, but it
must run on a workstation where the ESAPI runtime and the DB Daemon are
reachable.

## Build

The project uses an SDK-style csproj targeting `net461` with C# 5. Dependencies
are pulled from NuGet (`fo-dicom.Desktop` 4.0.8, `Newtonsoft.Json`).

```
cd VelocityBridge.ESAPI
build.bat
```

or with Visual Studio / `dotnet`:

```
dotnet build VelocityBridge.ESAPI.csproj -c Debug
```

The output executable is `bin\Debug\FLINT.exe`. The ESAPI references point at
`C:\esapi\API\`; change the `<HintPath>` entries in
`VelocityBridge.ESAPI.csproj` if your ESAPI installation lives elsewhere.

## Usage

### GUI workflow

1. Open `FLINT.exe` on the Eclipse workstation.
2. In **Step 1: Data preparation**, click **Connect Eclipse**, enter the
   patient ID and click **Search Patient**. Under **DICOM DB Daemon Settings**
   enter the daemon AE title, IP and port and the local AE title and port,
   then check them with **Test Connection**.
3. Select the 0% and 50% phases in the 4DCT image list, choose the output
   folder and the engine branch:
   - **Velocity AI**: **Export Selected 4DCT Phases** writes both phases (CT
     and RTSTRUCT) to `<folder>/<patient ID>/Phase_0` and `Phase_50`. Run
     the registration in Velocity and export the BDF.
   - **Eclipse DIR**: **Prepare Exp reference** exports both phases, builds
     the ExpRef series, pushes it to Eclipse and verifies it. In Eclipse,
     register the ExpRef series (fixed) to the inspiration series (moving)
     with a rigid + deformable registration and export the DR object to the
     shared folder.
   - **Plastimatch (local)**: **Run Registration (Plastimatch)** exports both
     phases, runs the registration into
     `<folder>/<patient ID>/Plastimatch`, and enters `vf.mha` as the DVF
     file for Step 2, switching to that tab.
4. In **Step 2: FLINT & Import**, point at the DVF file (Velocity BDF, Eclipse
   DICOM DR or Plastimatch `vf.mha`) and choose the reference data (default:
   the Step 1 export, i.e. `Phase_50/CT` and its RTSTRUCT). Select the
   ventilation metric (**Jacobian**, **HU (density)** or **Both**), adjust
   the options and click
   **Process DVF & Generate Functional-Lung Structures**. The HU metric needs
   the 0% phase CT, which is taken from the Step 1 export (`Phase_0/CT`).
   The generated RTSTRUCT files are pushed back to Eclipse via C-STORE when
   *Auto C-STORE back to Eclipse after DVF processing* is ticked;
   **Re-send C-STORE to Eclipse** resends them. The results are written to
   `<folder>/BDF_Output_<patient ID>`.
5. Review the **DIR QA Results** panel. A red warning appears if registration
   folding (`detJ < 0`) or non-finite values are found within the lung region.

### Headless mode

The same pipeline can run without ESAPI or the GUI:

```
FLINT.exe --config config.json
```

`-c` is accepted as an alias. The exit code is 0 when processing succeeds,
1 when it fails and 2 on an unhandled error. The config file follows the
`BdfProcessingConfig` schema; omitted keys take the defaults:

```json
{
  "bdf_path": "C:\\data\\Phase50_4DCT.bdf",
  "dvf_type": "auto",
  "metric": "jacobian",
  "ct_dir": "C:\\data\\Phase_50\\CT",
  "rtstruct_path": "C:\\data\\Phase_50\\RTSTRUCT\\RTSTRUCT_1.dcm",
  "output_dir": "C:\\data\\BDF_Output",
  "options": {
    "smooth_sigma_mm": 2.0,
    "exclude_gtv": true,
    "percentile_threshold": 75,
    "output_rtstruct": true,
    "output_jacobian_nifti": true,
    "output_ventilation_nifti": true,
    "output_manifest": true
  }
}
```

| Key | Meaning |
| --- | --- |
| `bdf_path` / `dvf_path` | DVF file: Velocity `.bdf`, Eclipse DICOM DR `.dcm`, or Plastimatch vf `.mha` / `.mhd`. `dvf_path` is used when both are given. |
| `dvf_type` | `auto` (default, detected from the file content), `bdf`, `dr` or `vf` |
| `metric` | `jacobian` (default), `hu` or `both` |
| `ct_dir` | Reference (50% phase, end-expiration) CT directory |
| `insp_ct_dir` | Inspiration (0% phase) CT directory; required for `hu` and `both` |
| `rtstruct_path` | Reference RTSTRUCT holding the lung and, optionally, GTV contours |
| `lung_contours_json` | Lung contours exported by Step 1 as JSON; used when no RTSTRUCT is given |
| `output_dir` | Output directory |
| `options.smooth_sigma_mm` | DVF Gaussian smoothing sigma in mm (default 2.0; 0 disables smoothing) |
| `options.ct_sigma_mm2` | CT pre-smoothing variance for the HU metric in mm^2 (default 1.5) |
| `options.exclude_gtv` | Exclude the GTV region (default `true`) |
| `options.percentile_threshold` | Percentile of the functional tiers (default 75) |
| `options.output_*` | `output_rtstruct`, `output_jacobian_nifti`, `output_ventilation_nifti`, `output_hu_nifti`, `output_manifest` (all default `true`) |

`rtstruct_path` is optional; when absent, lung masks are taken from the JSON
contour file (`lung_contours_json`) or, in the GUI, auto-fetched from the
Eclipse 50% phase structure set. A `result.json` containing outputs,
statistics, and the DIR QA block is written into the output directory.

## Output

Step 1 writes the exported phases and the engine artifacts under the output
folder:

```
<folder>/<patient ID>/
├── Phase_0/CT, Phase_0/RTSTRUCT      # 0% phase (all engine branches)
├── Phase_50/CT, Phase_50/RTSTRUCT    # 50% phase (all engine branches)
├── ExpRef/CT                         # rebuilt expiration copy (Eclipse DIR)
└── Plastimatch/                      # vf.mha, register_cmd.txt, roi.mha,
                                      # plastimatch_run.json (Plastimatch)
```

Step 2 writes its results into the output directory
(`<folder>/BDF_Output_<patient ID>` in the GUI):

| File | Description |
| --- | --- |
| `jacobian.nii.gz` | Jacobian determinant volume (float32 NIfTI-1) |
| `ventilation.nii.gz` | `det(J) - 1` ventilation surrogate volume |
| `functional_lung_for_eclipse.rtstruct.dcm` | RTSTRUCT with FunctionalLung_High/Intermediate/Low and the lung contours |
| `hu_ventilation.nii.gz` | HU ventilation volume (HU metric only) |
| `functional_lung_hu_for_eclipse.rtstruct.dcm` | RTSTRUCT with FunctionalLung_HU_High/Intermediate/Low and the lung contours (HU metric only) |
| `manifest.json` | Inputs (with the SHA-256 of the DVF file), parameters, statistics and produced outputs |
| `result.json` | Pipeline result with outputs, statistics, DIR QA (headless mode only) |
| `processing_log.txt` | Activity log written by the GUI workflow |
| `lung_contours.json` | Lung and GTV contours fetched from the Eclipse 50% phase structure set when the reference folder holds no RTSTRUCT (GUI only) |

## Project layout

```
FLINT/
├── VelocityBridge.sln
├── VelocityBridge.ESAPI/
│   ├── VelocityBridge.ESAPI.csproj # SDK-style project file (net461, C# 5, FLINT.exe)
│   ├── build.bat                   # build script
│   ├── Program.cs                  # entry point + headless --config mode
│   ├── MainForm.cs                 # WinForms UI (Step 1 / Step 2 tabs)
│   ├── SettingsManager.cs          # persisted user settings (JSON)
│   ├── BdfProcessingConfig.cs      # pipeline configuration and options
│   ├── BdfProcessor.cs             # pipeline orchestrator
│   ├── DvfField.cs                 # engine-agnostic DVF (grid, origin, pre-matrix)
│   ├── BdfParser.cs                # Velocity BDF reader
│   ├── DrParser.cs                 # Eclipse DICOM DR reader
│   ├── VfMhaParser.cs              # Plastimatch vf (.mha / .mhd) reader
│   ├── JacobianEngine.cs           # gradients, det(J), functional masks, DIR QA
│   ├── HuVentilationEngine.cs      # HU (density) ventilation metric
│   ├── GaussianFilter3D.cs         # separable 3D Gaussian smoothing
│   ├── CtResampler.cs              # slice-spacing uniformity + resampling
│   ├── ExpRefBuilder.cs            # ExpRef series for the Eclipse DIR branch
│   ├── PlastimatchRunner.cs        # Plastimatch register driver (local DIR)
│   ├── RtstructWriter.cs           # mask -> RTSTRUCT writer
│   ├── ContourTracer.cs            # marching-squares contour tracing
│   ├── PolygonFiller.cs            # scan-line polygon rasterization
│   ├── NiftiWriter.cs              # minimal NIfTI-1 writer
│   ├── DicomDaemonService.cs       # C-FIND / C-MOVE / C-STORE client
│   ├── DicomStoreService.cs        # local C-STORE SCP
│   └── PhaseDetector.cs            # 0%/50% phase detection from image IDs
├── LICENSE
└── README.md
```

## Notes and limitations

- **ESAPI licensing.** The ESAPI assemblies are proprietary Varian libraries
  and are not distributed with this repository; you build against your own
  `C:\esapi\API\` installation.
- **Slice thickness.** Some Eclipse 4DCT protocols alternate slice thickness,
  which breaks Velocity registration. In the Velocity and Plastimatch branches
  FLINT detects non-uniform spacing and resamples the exported CT to a uniform
  grid before registration, then C-STOREs the resampled data back; the Eclipse
  DIR branch rebuilds the ExpRef series instead.
- **Trademarks.** Eclipse, ESAPI, and Velocity are trademarks of Varian Medical
  Systems. This project is an independent community tool; it is not affiliated
  with, endorsed by, or sponsored by Varian.

## Disclaimer

**Not a medical device.** FLINT is research software, not a certified medical
device. It has not been reviewed or approved by any regulatory authority
(e.g. the U.S. FDA, or the competent authorities under the EU MDR), and it does
not provide medical advice, diagnosis, or treatment recommendations.

**Research use only.** The software is intended for research, teaching, and
internal evaluation. It computes research-grade contours from deformable
registration surrogates; the DIR QA panel and the resulting structure set must
be carefully reviewed by a qualified professional before any use in a
treatment workflow.

**Institutional responsibility.** Whether, and under what conditions, any
output of this software may be used in clinical practice is the sole
responsibility of the institution and its qualified users, subject to their
local laws, regulations, and institutional review processes. The authors make
no warranty of fitness for any particular purpose and accept no liability for
any use of the software or its outputs. The full disclaimer is provided by the
MIT license in [LICENSE](LICENSE).

## Development notes

- **Language level.** The project targets .NET Framework 4.6.1 with **C# 5**.
  Do not use C# 6+ syntax (string interpolation, `out var`, expression-bodied
  members, null-conditional `?.`, `is` pattern matching). `async`/`await` is
  allowed.
- **ESAPI thread affinity.** Every ESAPI call must run on the same UI thread
  that called `CreateApplication()`; calling from a worker thread aborts the
  process. Long operations run on a `BackgroundWorker`, but they must not touch
  ESAPI objects.
- **fo-dicom 4.0.8 is pinned intentionally.** Some `Get<T>` helpers are marked
  obsolete in 4.x; the warning is suppressed via `NoWarn CS0618`.
- **Array conventions.** The BDF parser returns the DVF as `[z, y, x, 3]` with
  components `(dx, dy, dz)` in mm. `JacobianEngine.Gradient3D` returns the
  (z, y, x) derivative components and takes the spacing as `(sz, sy, sx)`.
- **ESAPI references** use `HintPath C:\esapi\API\`; adjust if your Eclipse
  installation lives elsewhere.
- **Testing.** There is no automated test suite; build with `build.bat` and
  run the headless `--config` mode on a sample case as a smoke test.

## License

MIT; see [LICENSE](LICENSE).
