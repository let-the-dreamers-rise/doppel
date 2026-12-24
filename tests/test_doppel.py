import re

import numpy as np
import pydicom
import pytest

import synthetic
from doppel import ct
from doppel import solve as S
from doppel import toolpath as TP
from doppel import u1
from doppel.check import check
from doppel.cli import main


@pytest.fixture(scope="module")
def solvers():
    return S.Solver(), S.SingleFilamentBaseline()


@pytest.fixture(scope="module")
def series(tmp_path_factory):
    d = tmp_path_factory.mktemp("ct")
    synthetic.write(d, 0.7)
    return d


def _err(solver, h):
    i = h - S.HU_GRID[0]
    target = S.hu(solver.target_mu[i], solver.mu_water)
    return S.hu(solver.fractions[i] @ solver.fil_mu.T, solver.mu_water) - target


# --- material solve

@pytest.mark.parametrize("h", [-800, -300, -100, 40, 300, 1000, 1500])
def test_doppel_stays_within_tolerance_at_four_voltages(solvers, h):
    sv, _ = solvers
    x = sv.fractions[h - S.HU_GRID[0]]
    assert np.all(np.abs(sv._error_hu(x, h - S.HU_GRID[0])) <= sv.tolerance_hu + 0.5)


def test_soft_tissue_needs_one_filament_and_spongy_bone_two(solvers):
    sv, _ = solvers
    used = (sv.fractions > 0).sum(axis=1)
    assert used[40 - S.HU_GRID[0]] == 1
    assert used[300 - S.HU_GRID[0]] == 2


def test_no_bismuth_only_voxels(solvers):
    """Bismuth alone matches 80 and 120 kVp for dense bone but misses 100 kVp by over 100 HU."""
    sv, _ = solvers
    only_bi = (sv.fractions[:, 3] > 0.05) & (sv.fractions[:, :3].sum(axis=1) < 0.05)
    assert not only_bi.any()


def test_full_mix_is_exact_where_it_can_be():
    sv = S.Solver(tolerance_hu=0)
    for h in (-800, -100, 40, 300, 1000):
        assert np.all(np.abs(_err(sv, h)) < 1)


def test_single_filament_misses_spongiosa_at_80_kvp(solvers):
    _, base = solvers
    e = _err(base, 300)
    assert abs(e[1]) < 1          # matched at the scan's own 120 kVp
    assert e[0] > 100             # but wrong at 80 kVp


def test_single_filament_cannot_reach_cortical_bone(solvers):
    sv, base = solvers
    assert _err(base, 1900)[1] < -400
    assert abs(_err(sv, 1900)[1]) < 50


def test_fractions_are_printable(solvers):
    sv, _ = solvers
    assert (sv.fractions >= 0).all()
    assert (sv.fractions.sum(axis=1) <= 1 + 1e-4).all()


# --- cells

def test_dither_conserves_each_toolheads_share():
    rng = np.random.default_rng(0)
    f = np.zeros((20, 30, 30, 4))
    f[..., 1] = 0.6
    f[..., 2] = 0.05 + 0.1 * rng.random((20, 30, 30))
    tool, rate = TP.dither(f)
    assert np.allclose(TP.realized_fractions(tool, rate, 4), f.reshape(-1, 4).mean(axis=0), atol=0.01)


@pytest.mark.parametrize("pixel, cell", [(0.97, 0.485), (0.66, 0.66), (0.21, 0.42)])
def test_resample_gives_printable_cells(pixel, cell):
    vol = np.arange(2 * 8 * 8, dtype=float).reshape(2, 8, 8)
    out, c = TP.resample(vol, pixel)
    assert c == pytest.approx(cell)
    assert out.shape[1] * c == pytest.approx(8 * pixel)
    assert out.mean() == pytest.approx(vol.mean())


def test_body_mask_drops_the_couch_and_keeps_air_inside():
    hu = synthetic.image(0)
    m = TP.body_mask(hu)
    assert m[43, 48] and hu[43, 48] < -900
    assert not m[91].any() and hu[91].min() > 0


# --- scans

def test_series_is_sorted_and_spaced_by_position(series):
    scan = ct.load(series)
    assert scan.hu.shape == (3, 96, 96)
    assert scan.slice_mm == pytest.approx(1.5)            # not the 2.0 mm slice thickness
    ring = scan.hu[:, 43, 48 + 16]
    assert ring[0] > ring[1] > ring[2]                    # z = -3, -1.5, 0


def test_other_voltage_is_flagged(tmp_path):
    synthetic.write(tmp_path, 0.7, count=1, kvp=80)
    assert any("80 kVp" in n for n in ct.load(tmp_path).notes)


def test_folder_without_ct_is_refused(tmp_path):
    (tmp_path / "a.txt").write_text("hello")
    with pytest.raises(ValueError, match="No CT slices"):
        ct.load(tmp_path)


# --- G-code

def _print(series, tmp_path, *extra):
    out = tmp_path / "p.gcode"
    code = main(["make", str(series), "-o", str(out), *extra])
    return code, out.read_text() if out.exists() else ""


def test_gcode_passes_the_u1_check(series, tmp_path):
    code, g = _print(series, tmp_path)
    r = check(g)
    assert code == 0 and r.ok, r.problems
    assert r.max_z == pytest.approx(5.0, abs=0.21)        # 3 x 1.5 mm plus a 0.4 mm base
    assert g.index("BED_MESH_CALIBRATE") < g.index(";LAYER_CHANGE")
    assert g.rstrip().endswith("TIMELAPSE_STOP")


def test_every_swap_primes_on_the_tower_first(series, tmp_path):
    _, g = _print(series, tmp_path)
    swaps = []
    for part in re.split(r"\nM400\nT\d\n", g)[1:]:
        start = re.search(r"^G0 X([\d.]+)", part, re.M)
        swaps.append((start[1], re.search(r"^G1 X([\d.]+)", part[start.end():], re.M)[1]))
    assert len(swaps) > 10
    assert {round(float(b) - float(a), 2) for a, b in swaps} == {u1.TOWER_WIDTH_MM}


def test_extrusion_matches_the_wanted_volume():
    tool = np.full((4, 20, 20), 1, dtype=np.int8)
    rate = np.full((4, 20, 20), 0.5)
    g, info = u1.write(tool, rate, 0.6, u1.PrintSettings(base_layers=0))
    volume = 4 * 0.2 * (20 * 0.6) ** 2 * 0.5
    assert info["tool_changes"] == 0                      # so no tower either
    assert info["filament_mm"][1] * u1.FILAMENT_AREA == pytest.approx(volume, rel=1e-6)
    assert check(g).ok


def test_layers_cross():
    tool = np.full((2, 10, 10), 1, dtype=np.int8)
    g, _ = u1.write(tool, np.full((2, 10, 10), 0.5), 0.6, u1.PrintSettings(base_layers=0))
    a, b = g.split(";LAYER_CHANGE")[1:]
    axis = [len(set(re.findall(r"G1 X([\d.]+) Y[\d.]+ E", s))) for s in (a, b)]
    assert axis == [2, 10]


def test_too_large_a_phantom_is_refused():
    with pytest.raises(ValueError, match="doesn't fit"):
        u1.place(260, 260, tower=True)
    phantom, tower = u1.place(120, 240, tower=True)
    assert tower[0] - (phantom[0] + 120) == u1.TOWER_GAP_MM


@pytest.mark.parametrize("old, new, message", [
    (r"G0 X\d+", "G0 X999", "off the bed"),
    (r"M10[49].*\n", "", "cold"),
    (r"PRINT_END", "", "never turned off"),
    (r"M190 S\d+", "M190 S140", "bed at 140"),
    (r"BED_MESH_CALIBRATE", "BED_MESH_CALIBRAT", "unknown command"),
    (r"\nT2\n", "\nT7\n", "doesn't exist"),
])
def test_checker_notices(series, tmp_path, old, new, message):
    _, g = _print(series, tmp_path, "--slices", "1:1")
    assert message in " ".join(check(re.sub(old, new, g, count=0 if "M10" in old else 1)).problems)


@pytest.mark.parametrize("extra, message", [
    (["--crop", "200,0,10,10"], "outside"), (["--slices", "9:12"], "outside"), (["--crop", "0,0,8,8"], "No tissue")])
def test_bad_requests_get_a_clear_message(series, tmp_path, capsys, extra, message):
    assert _print(series, tmp_path, *extra)[0] == 2
    assert message in capsys.readouterr().err


@pytest.mark.parametrize("extra, message", [
    (["--slices", "9:3"], "within 1:3"), (["--slices", "0:2"], "within 1:3"), (["--slices", "two"], "2 whole numbers"),
    (["--crop", "1,2"], "4 whole numbers"), (["--crop", "0,0,9999,10"], "outside"), (["--slab-mm", "-3"], "above 0"), (["--slab-mm", "inf"], "above 0"),
    (["--slab-mm", "nan"], "above 0"), (["--slab-mm", "1000"], "at most 270"), (["--tolerance", "nan"], "0 or more"),
    (["--layer-mm", "2"], "between"), (["-o", "/no/such/folder/x.gcode"], "doesn't exist")])
def test_a_wrong_option_gets_a_message_and_writes_nothing(series, tmp_path, capsys, extra, message):
    out = tmp_path / "x.gcode"
    assert main(["make", str(series), "-o", str(out), *extra]) == 2
    assert message in capsys.readouterr().err and not out.exists()


def edit(folder, change):
    for f in sorted(folder.iterdir()):
        ds = pydicom.dcmread(f)
        change(ds)
        ds.save_as(f, enforce_file_format=True)


@pytest.mark.parametrize("name,value", [("PixelSpacing", None), ("PixelSpacing", [0, 0]), ("Rows", None), ("SamplesPerPixel", 3)])
def test_a_damaged_header_is_not_a_slice(tmp_path, name, value):
    synthetic.write(tmp_path, 0.7)
    edit(tmp_path, lambda ds: setattr(ds, name, value))
    with pytest.raises(ValueError, match="No CT slices"):
        ct.load(tmp_path)


def test_empty_rescale_and_negative_thickness_fall_back(tmp_path):
    synthetic.write(tmp_path, 0.7, count=1)
    whole = ct.load(tmp_path)

    def change(ds):
        ds.RescaleSlope, ds.SliceThickness = None, -2.0
    edit(tmp_path, change)
    scan = ct.load(tmp_path)
    assert np.array_equal(scan.hu, whole.hu) and scan.slice_mm == 2.0


def test_an_image_cut_short_is_refused(tmp_path):
    synthetic.write(tmp_path, 0.7, count=1)
    edit(tmp_path, lambda ds: setattr(ds, "PixelData", ds.PixelData[:1000]))
    with pytest.raises(ValueError, match="couldn't be read"):
        ct.load(tmp_path)


def test_slices_without_positions_take_their_thickness(tmp_path):
    synthetic.write(tmp_path, 0.7)
    order = iter([2, 0, 1])

    def change(ds):
        del ds.ImagePositionPatient
        ds.InstanceNumber = next(order)
    edit(tmp_path, change)
    scan = ct.load(tmp_path)
    assert len(scan.hu) == 3 and scan.slice_mm == pytest.approx(2.0)
    assert any("2.0 mm apart" in n for n in scan.notes)


def test_checker_wants_a_real_end_and_a_real_speed(series, tmp_path):
    out = tmp_path / "p.gcode"
    main(["make", str(series), "-o", str(out)])
    text = out.read_text()
    assert "the heaters are never turned off" in check(text.replace("\nPRINT_END", "\n; PRINT_END")).problems
    assert any("no speed" in p for p in check(text + "\nG1 X100 Y100 F0\n").problems)
