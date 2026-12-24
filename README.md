# <img src="web/logo.svg" width="30" alt=""> DOPPEL

![A CT slice of a spine, half as scanned and half as the map of which toolhead prints each cell](figures/cover.jpg)

**[Open the web app](https://doppel-phantom.vercel.app)**. It runs in your browser, and your files stay on your computer.

DOPPEL turns a patient's CT scan into G-code for a four-toolhead printer such as the Snapmaker U1. The print is meant to scan like the patient, and not only at the tube voltage the scan was taken at.

> Research phantom software. It is not a medical device, and nothing it makes is for diagnosis or treatment.

## The problem

Hospitals and imaging researchers use anthropomorphic phantoms to:
- check scanners;
- plan and verify radiotherapy;
- test CT software, including AI models.

Commercial phantoms are generic and expensive. PixelPrint (Mei, Noël et al.) showed that a desktop FFF printer can go straight from DICOM to G-code by varying how much filament fills each voxel. Soft tissue came out within about 10–15 HU of the patient, but two gaps remain:

- **Not every filament follows tissue across energies.** A filament's attenuation curve has its own shape. PixelPrint's stone and calcium-doped filaments followed bone well on spectral CT; in DOPPEL's simulation of the filaments it loads, one filament alone is about 60 HU too high in spongy bone at 80 kVp and 55 HU too low at 120.
- **Cortical bone is out of reach.** Calcium-filled filaments are too light. Dense cortical bone would need more than 100 % fill. The published phantoms miss it by about 150 HU (stone filament) and 514 HU (calcium-doped filament).

## How DOPPEL works

1. **Patient attenuation.** Each voxel's CT number is turned into a full attenuation curve μ(E), by interpolating between ICRU Report 46 tissues (lung, adipose, muscle, spongiosa, cortical bone). Element data are the Elam/NIST tables via `xraydb`.
2. **Per-voxel material fit.** The four filaments are TPU 95A, PLA, hydroxyapatite-PLA and bismuth-oxide-PLA; the rest of a voxel is air. DOPPEL uses one filament where one stays within 20 HU of the patient at 80, 100, 120 and 140 kVp, the best pair where one doesn't, and a non-negative least-squares fit of all four where no pair does. Checking four voltages matters: a voxel filled one third with bismuth-PLA matches dense bone at 80 and 120 kVp, but misses it by 140 HU at 100 kVp, because of bismuth's K-edge.
3. **Toolpath.** Each raster segment gets one toolhead, chosen by 3D error diffusion, and an extrusion rate equal to the voxel's total fill. Every voxel's mix averages out over the segments inside it. The output is G-code with T0–T3 tool changes, Snapmaker's own U1 start and end code, a prime tower and a solid two-layer base.
4. **G-code check.** Every file is read back move by move and checked against the U1's bed, height, temperature and flow limits, and its known commands, before you get it.
5. **Digital-twin CT.** A polychromatic CT simulation scans the patient and the planned print the same way, with energy-integrating detection, water beam-hardening correction and filtered back-projection. That shows how far apart they read at each tube voltage.

6. **Calibration.** The model starts from vendor densities. A 12-pad coupon (each filament at 100, 60 and 30 % fill), scanned once, gives the density each filament really prints at. DOPPEL then solves the whole mix again with those numbers.
7. **Comparison.** Open a CT scan of the print and DOPPEL finds how it lay on the table (turned, moved or mirrored), lines it up with the patient slice and reports bias, mean absolute error and the share of voxels within 50 HU for each tissue.

The four separate toolheads matter here. Each filament keeps its own nozzle, so bismuth or hydroxyapatite left in a nozzle cannot smear into the PLA and TPU lines.

## Results so far (simulation, December 2026)

First-order CT numbers under modelled spectra (8 mm Al + 0.2 mm Cu; mean detected energy about 55 keV at 80 kVp and 72 keV at 120 kVp):

| Patient tissue (120 kVp) | One filament, error at 80 / 120 kVp | DOPPEL, error at 80 / 120 kVp |
|---|---|---|
| Soft tissue, 40 HU | −18 / 0 HU | −9 / +9 HU |
| Spongy bone, 300 HU | +148 / 0 HU | 0 / 0 HU |
| Cortical bone, 1,900 HU | −790 / −570 HU | −70 / −23 HU |

The one-filament error at cortical bone (−570 HU at 120 kVp) has the same size as the 514 HU deficit that was measured on real calcium-doped prints.

Digital-twin CT of a real spine slice (pydicom test data, 0.66 mm pixels), 3 mm printed slab, mean error of phantom vs patient:

| Region | kVp | One filament: bias / mean abs. error | DOPPEL: bias / mean abs. error |
|---|---|---|---|
| Spongy bone | 80 | +61 / 61 HU | 0 / 20 HU |
| Spongy bone | 120 | −55 / 55 HU | 0 / 14 HU |
| Dense bone | 80 | +24 / 25 HU | +11 / 19 HU |
| Dense bone | 120 | −45 / 45 HU | +8 / 13 HU |
| Soft tissue | 80 | −4 / 10 HU | −9 / 11 HU |
| Soft tissue | 120 | +2 / 5 HU | +1 / 8 HU |

DOPPEL removes the average offset in spongy bone at every voltage simulated, 100 and 140 kVp included, while one filament swings from +61 HU at 80 kVp to −84 HU at 140. Two honest limits:
- Dithering leaves point-to-point texture. At 100 kVp, close to where one filament happens to match, that filament is slightly better point by point in spongy bone (14 HU against 16).
- Soft tissue gains nothing: 11 HU against 10 at 80 kVp, and 8 against 5 at 120.

Run `pip install -e ".[dev]"`, then `python scripts/twin_demo.py`, to get these numbers yourself.

![Simulated error at 80 kVp: one filament against DOPPEL](figures/error.jpg)

![Twin CT](figures/doppel_twin_ct.png)

## What is not validated yet

- Nothing has been printed or scanned. The printed density of each filament, TPU's exact composition and the true scanner spectra are assumptions, and they come first in the validation plan.
- The G-code has not run on a U1. It passes DOPPEL's own check, but temperatures, retraction and flow for the filled filaments need tuning on the machine.
- The twin CT is 2D, with a simple scanner model: no scatter, no noise, no bow-tie filter.

## Validation plan (with a U1)

The software for each step is ready; the printer and the scans are what is missing.

1. Print the coupon (`doppel coupon`) and scan it at 80 and 120 kVp on a clinical or micro-CT scanner.
2. Feed the readings to `doppel calibrate` or the Calibrate section of the web app.
3. Print the spine slab and open its scan under Compare. The bar is PixelPrint's published errors (soft tissue under 15 HU; cortical bone 150–514 HU).
4. Publish the coupon data, so that any U1 owner can calibrate their own filaments.

## Usage

In the browser: start the web app,

```bash
cd web
npm install
npm run build
python3 -m http.server 8766   # then open http://localhost:8766
```

then drop a scan or a folder, choose a region if you want one, and download the G-code. Nothing is uploaded.

On the command line:

```bash
pip install -e .
doppel make path/to/dicom_folder -o phantom.gcode --slices 40:46 --crop 180,200,150,150
doppel make web/sample-spine.dcm -o phantom.gcode --slab-mm 3   # the sample slice in this repository
doppel check phantom.gcode
```

Calibrate the filaments, then print with your numbers:

```bash
doppel coupon -o coupon.gcode                        # 85 x 65 x 10 mm, about 2.4 h
doppel calibrate readings.csv --kvp 120 -o my.json   # columns: toolhead, fill, hu
doppel make path/to/dicom_folder -o phantom.gcode --calibration my.json
```

The web app reads and writes the same calibration file, and can take the readings from the coupon's scan with three taps. Many scanners stop at 3,071 HU, which full-fill bismuth-PLA exceeds: leave clipped readings out. The calibration corrects density only. If a filament holds more or less filler than its label says, it is exact at the voltage of the scan and drifts away from it.

Send a file to the printer over the network:

```bash
doppel send phantom.gcode --printer 192.168.1.50
```

It runs the check first, then uploads through Moonraker, the server that the U1 runs. It never starts a print. The upload is tested against Moonraker 0.11, not yet against a U1.

The web app can also save its predicted scan of the slice on screen as DICOM (80 or 120 kVp), for your own viewer. That file holds no patient name or ID, but it is still a likeness of the scan it came from.

`--slices` counts from 1 and `--crop` is X,Y,WIDTH,HEIGHT in pixels. The scanner couch is removed unless you pass `--keep-all`. `doppel make --help` lists the rest.

Scans must be uncompressed CT DICOM (`gdcmconv --raw in.dcm out.dcm` decompresses one). DOPPEL resamples the pixels to 0.4–0.8 mm lines, which the U1's stock 0.4 mm hardened nozzle can print. The filled filaments may still clog a 0.4 mm nozzle; if they do, 0.6 mm is the fallback.

Tests:

```bash
pip install -e ".[dev]"
pytest                                # solver, scans, G-code, checker, calibration, upload
cd web && npm install && npm run build
npm test                              # same G-code and tables as Python, calibration, rescans, DICOM
```

## Sources

- K. Mei et al., "PixelPrint: three-dimensional printing of patient-specific soft tissue and bone phantoms for CT", SPIE Medical Imaging 2022, https://doi.org/10.1117/12.2647008
- K. Mei et al., "Design and fabrication of 3D-printed patient-specific soft tissue and bone phantoms for CT imaging", Scientific Reports 2023, https://doi.org/10.1038/s41598-023-44602-9
- P. Pasyar et al., "PixelPrint: Generating Patient-Specific Phantoms for Spectral CT using Dual Filament 3D Printing", SPIE Medical Imaging 2024, https://doi.org/10.1117/12.3006512
- ICRU Report 46, Photon, Electron, Proton and Neutron Interaction Data for Body Tissues (1992).
- W. T. Elam, B. D. Ravel, J. R. Sieber, "A new atomic database for X-ray spectroscopic calculations", Radiation Physics and Chemistry 63 (2002), via xraydb.
- The U1 start and end G-code and machine limits come from Snapmaker's own U1 profile in [Snapmaker/OrcaSlicer](https://github.com/Snapmaker/OrcaSlicer) (AGPL-3.0).
- The sample spine slice is `CT_small.dcm` from the pydicom test data.

## Licence

AGPL-3.0, see [LICENSE](LICENSE), because the start and end G-code comes from Snapmaker's AGPL-3.0 printer profile.
