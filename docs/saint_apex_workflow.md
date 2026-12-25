# SAINT and APEX mask workflow

## Create SAINT baseline masks

Run a baseline integration with the experiment's usual SAINT setup and new-mask mode. In the command file, this is `/AMNAME=$NEW`. SAINT writes files such as `PREFIX_am_01_0001.sfrm` in the configured output directory. Use that output directory as the Python script's `--template-dir`.

The baseline masks retain detector exclusions already established by SAINT, such as inactive detector regions or a beamstop exclusion, when present. The Python scripts use these masks as templates.

## Apply one static mask

1. Run `scripts/generate_apex_mask.py` with the original diffraction-image directory, baseline-mask directory, a new output directory, and the image prefix.
2. Review the scan previews and `mask_summary.csv`. The output mask uses the union of the scan-specific persistent-arc regions and the intersection of baseline active pixels.
3. In APEX 6 Integration Options, use **Use Pre-Existing Static Mask from File** and select the generated `PREFIX_arc_static._am` file.
4. Integrate the ordinary diffraction `.sfrm` images with the experiment's normal integration setup.
5. Check the SAINT listing for `Active pixel mask read from ...` and review the integration output.

The static output is one combined detector mask for all scans in that run. Create a different output directory for a new mask calculation so earlier results are not overwritten.

## Apply per-frame dynamic masks

1. Run `scripts/generate_apex_dynamic_mask.py` with the same input and baseline directories and a separate output directory.
2. Review the scan previews and summary.
3. In APEX 6, choose **Use Pre-Existing Dynamic Masks**. The SAINT command uses `/AMNAME=$DYN`.
4. Keep the starting image filename set to the ordinary diffraction image, such as `PREFIX_01_0001.sfrm`. SAINT matches each frame to its dynamic mask using names such as `PREFIX_dm_01_0001.sfrm`.
5. Check the SAINT listing to confirm dynamic masks were found and read.

The current dynamic script requires every scan to have the same complete frame range. It writes one mask file for every frame unless the short-output option is used for a format check. A shortened sequence is not suitable for a complete scan integration.

## Read-back and scientific review

A successful file read confirms that SAINT recognized the mask format. It does not establish that the threshold selection excludes only unwanted signal. Inspect previews against the raw frames and review reflections that overlap masked regions before interpreting refined structures.

The Python scripts do not change the raw image files. They do not create a complete dataset-specific `integrate.slm` or `saint.ini`. Retain the original integration configuration and make a separate integration output set for any mask comparison.
