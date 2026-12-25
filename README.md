# APEX / SAINT mask tools

Python scripts and operating notes for creating Bruker detector active masks from SFRM diffraction images.

## Choose a workflow

- `scripts/generate_apex_mask.py` creates one static Bruker `ACTIVE MASK` file with the `._am` extension. It analyzes each scan, combines the detected persistent-arc exclusions, and preserves the inactive pixels in the supplied SAINT baseline masks.
- `scripts/generate_apex_dynamic_mask.py` creates `dm` SFRM masks for individual frames. This version requires the scans to have the same complete frame range.

Both scripts read the original diffraction frames and write results to a separate output directory. Review the previews before integrating. Detection thresholds are starting values from one high-pressure dataset and may need adjustment for different exposure times or backgrounds.

## Requirements

Use Python 3.9 or newer and install the packages listed in `requirements.txt`.

```powershell
python -m pip install -r requirements.txt
```

## Static mask

Input diffraction images should follow this naming form.

```text
PREFIX_01_0001.sfrm
PREFIX_01_0002.sfrm
PREFIX_02_0001.sfrm
```

First run SAINT with its new-mask mode (`/AMNAME=$NEW`) to create one baseline mask per scan. Keep those files in a separate template directory. Expected names look like `PREFIX_am_01_0001.sfrm`.

Then run the generator.

```powershell
python .\scripts\generate_apex_mask.py `
  --input-dir "D:\experiment\images" `
  --template-dir "D:\experiment\saint-baseline" `
  --output-dir "D:\experiment\mask-output" `
  --prefix sample
```

The script discovers scan and frame numbers from filenames. Different scans can contain different numbers of frames, but frame numbering within each scan must be continuous. Detector image and baseline-mask dimensions must match.

The output directory contains one `PREFIX_arc_static._am` mask, CSV and text summaries, and PNG previews. In APEX 6, integrate the original SFRM images and select **Use Pre-Existing Static Mask from File**. See [SAINT and APEX workflow](docs/saint_apex_workflow.md).

## Dynamic masks

The dynamic generator uses the same input and baseline naming forms. This version requires the same number of scans and the same complete frame range for each scan.

```powershell
python .\scripts\generate_apex_dynamic_mask.py `
  --input-dir "D:\experiment\images" `
  --template-dir "D:\experiment\saint-baseline" `
  --output-dir "D:\experiment\dynamic-mask-output" `
  --prefix sample
```

It creates `PREFIX_dm_RUN_FRAME.sfrm` files. During integration, the starting image must still be the ordinary diffraction SFRM. Select **Use Pre-Existing Dynamic Masks** in APEX 6. The equivalent SAINT setting is `/AMNAME=$DYN`.

## Detection parameters

Both scripts accept options for the Gaussian background width, relative and absolute intensity thresholds, minimum component area, and mask dilation. Use `--help` to see the full argument list. Inspect the generated preview images and summaries before using a mask in a scientific data reduction.

## Scope

These scripts generate masks and document their use with SAINT/APEX. They do not generate a complete `integrate.slm` or `saint.ini`, because indexing, frame ranges, cell constraints, and integration settings depend on each dataset. Start from the integration setup for the experiment and change only the mask mode required by the chosen workflow.
