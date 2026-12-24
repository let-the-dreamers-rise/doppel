"""The coupon, the densities its scan gives, and the upload to a printer."""
import json
import threading
from email import message_from_bytes
from http.server import BaseHTTPRequestHandler, HTTPServer

import numpy as np
import pytest

from doppel import calibrate
from doppel.check import check
from doppel.cli import main
from doppel.materials import FILAMENTS, WATER
from doppel.physics import effective_mu, mu, spectrum
from doppel.send import base_url
from doppel.solve import CHECK_KVP, HU_GRID, Solver
from doppel.toolpath import body_mask, realized_fractions
from doppel.u1 import write

TRUE = [0.93, 0.97, 0.86, 1.06]


def reading(t, fill, kvp, density):
    """CT number of a pad whose filament really prints at `density` times the built-in one."""
    w, f = spectrum(kvp), FILAMENTS[t]
    water = effective_mu(mu(WATER, 1.0), w)
    return 1000 * (fill * density * effective_mu(mu(f.composition, f.density), w) / water - 1)


def all_readings(kvp):
    return [(t, fill, reading(t, fill, kvp, TRUE[t])) for t in range(4) for fill in calibrate.FILLS]


@pytest.fixture(scope="module")
def calibrated():
    return Solver(density=TRUE)


def test_coupon_prints_every_filament_at_every_fill():
    tool, rate, cell, footprint = calibrate.coupon()
    pad = (calibrate.PAD_MM / cell) ** 2 / footprint.size
    assert realized_fractions(tool, rate, 4) == pytest.approx([pad * sum(calibrate.FILLS)] * 4)
    text, info = write(tool, rate, cell, footprint=footprint)
    assert check(text).ok and info["size_mm"][2] == pytest.approx(10)


@pytest.mark.parametrize("kvp", [80, 120])
def test_readings_give_back_the_printed_density(kvp):
    assert calibrate.densities(all_readings(kvp), kvp) == pytest.approx(TRUE, abs=2e-4)
    assert calibrate.densities([(2, 0.6, reading(2, 0.6, kvp, 0.86))], kvp) == pytest.approx([1, 1, 0.86, 1], abs=2e-4)


@pytest.mark.parametrize("h", [-90, 45, 300, 700])
def test_calibrated_print_hits_the_target_where_the_uncalibrated_one_misses(calibrated, h):
    i = h - HU_GRID[0]

    def worst(fractions):
        """Worst error over four voltages when the filaments really print at TRUE."""
        return np.abs(calibrated._error_hu(fractions[i], i)).max()

    assert len(CHECK_KVP) == 4
    assert worst(calibrated.fractions) <= 20.5
    assert worst(Solver(density=1.0).fractions) > worst(calibrated.fractions) + 15


@pytest.mark.parametrize("readings, kvp, message", [
    ([], 120, "no readings"), ([(1, 1.0, 900)], 120, "right filament"), ([(5, 1.0, 0)], 120, "no toolhead"),
    ([(1, 1.4, 0)], 120, "fill"), ([(1, 1.0, float("nan"))], 120, "CT number"), ([(1, 1.0, 100)], 40, "tube voltage")])
def test_impossible_readings_are_refused(readings, kvp, message):
    with pytest.raises(ValueError, match=message):
        calibrate.densities(readings, kvp)


def test_csv_to_calibrated_print(tmp_path, capsys):
    sheet, cal = tmp_path / "r.csv", tmp_path / "c.json"
    sheet.write_text("Toolhead, Fill, HU\n" + "\n".join(f"T{t},{100 * f:.0f}%,{h:.1f}" for t, f, h in all_readings(120)))
    assert main(["calibrate", str(sheet), "--kvp", "120", "-o", str(cal)]) == 0
    assert calibrate.load(cal) == pytest.approx(TRUE, abs=1e-3)
    outs = [tmp_path / "a.gcode", tmp_path / "b.gcode"]
    for out, extra in zip(outs, [[], ["--calibration", str(cal)]]):
        assert main(["make", "web/sample-spine.dcm", "--slab-mm", "1", "-o", str(out), *extra]) == 0
    assert outs[0].read_text() != outs[1].read_text()
    sheet.write_text("toolhead,fill,hu\nT1,60\n")
    assert main(["calibrate", str(sheet), "--kvp", "120", "-o", str(cal)]) == 2
    assert "line 2" in capsys.readouterr().err
    cal.write_text("[]")
    assert main(["make", "web/sample-spine.dcm", "--calibration", str(cal), "-o", str(outs[0])]) == 2
    assert "isn't a DOPPEL calibration" in capsys.readouterr().err


# --- sending ---

@pytest.fixture
def printer():
    """A stand-in for Moonraker's upload endpoint; `seen` collects (path, api key, form fields)."""
    seen = []

    class Handler(BaseHTTPRequestHandler):
        def do_POST(self):
            raw = self.rfile.read(int(self.headers["Content-Length"]))
            form = message_from_bytes(b"Content-Type: " + self.headers["Content-Type"].encode() + b"\r\n\r\n" + raw)
            seen.append((self.path, self.headers["X-Api-Key"], {p.get_param("name", header="Content-Disposition"): p for p in form.get_payload()}))
            ok = self.headers["X-Api-Key"] != "wrong"
            self.send_response(201 if ok else 401)
            self.end_headers()
            self.wfile.write(json.dumps({"item": {"path": "p.gcode", "root": "gcodes"}, "action": "create_file"}).encode())

        def log_message(self, *args):
            pass

    server = HTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield f"127.0.0.1:{server.server_port}", seen
    server.shutdown()


def test_send_uploads_and_never_starts_the_print(printer, tmp_path, capsys):
    address, seen = printer
    out = tmp_path / "p.gcode"
    assert main(["coupon", "-o", str(out)]) == 0
    assert main(["send", str(out), "--printer", address, "--api-key", "k"]) == 0
    (path, key, form), = seen
    assert (path, key, set(form)) == ("/server/files/upload", "k", {"root", "file"})
    assert form["file"].get_payload(decode=True).decode().split() == out.read_text().split()
    assert form["file"].get_filename() == "p.gcode"
    assert main(["send", str(out), "--printer", address, "--api-key", "wrong"]) == 2
    assert "--api-key" in capsys.readouterr().err


def test_send_refuses_unsafe_gcode_and_bad_addresses(printer, tmp_path, capsys):
    address, seen = printer
    bad = tmp_path / "bad.gcode"
    bad.write_text("G0 X999 Y1\n")
    assert main(["send", str(bad), "--printer", address]) == 2 and not seen
    assert main(["send", str(bad), "--printer", address, "--force"]) == 0 and len(seen) == 1
    assert main(["send", str(bad), "--printer", "127.0.0.1:1", "--force"]) == 2
    assert "No answer" in capsys.readouterr().err
    assert base_url("u1.local") == "http://u1.local:7125" and base_url("https://p.example/") == "https://p.example:443"
    for wrong in ("ftp://x", "", "a:b"):
        with pytest.raises(ValueError):
            base_url(wrong)


@pytest.mark.parametrize("move", ["G1 Y999 F1000", "G1 X+500 Y50", "G92 X-100", "M109 S200 T7"])
def test_the_checker_refuses_what_it_cannot_vouch_for(move):
    report = check("\n".join(["G28", "T0", "M109 S220 T0", "G90", "M83", "G1 X50 Y50 Z1 F3000", move, "PRINT_END"]))
    assert len(report.problems) == 1


def test_both_legs_are_printed_and_the_couch_is_not():
    hu = np.full((60, 100), -1000.0)
    hu[10:40, 5:35] = hu[10:38, 60:90] = 40.0
    hu[50:52, :] = 0.0
    mask = body_mask(hu)
    assert mask[20, 20] and mask[20, 75] and not mask[51].any()
