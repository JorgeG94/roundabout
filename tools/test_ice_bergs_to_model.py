"""Tests of tools/ice_bergs_to_model.py (standard library only)."""

import contextlib
import io
import math
import os
import sqlite3
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ice_bergs_to_model as tool  # noqa: E402
from om1deg_prepare_inputs import NC3, write_nc3  # noqa: E402

NX, NY, LON0, LAT0 = 40, 12, 170.0, -72.0      # 1 x 0.5 degree cells across the dateline


def write_hgrid(path):
    nxp, nyp = 2 * NX + 1, 2 * NY + 1
    x = [LON0 + 0.5 * i for _ in range(nyp) for i in range(nxp)]
    y = [LAT0 + 0.25 * j for j in range(nyp) for _ in range(nxp)]
    area = [tool.R_EARTH ** 2 * math.radians(0.5)
            * (math.sin(math.radians(LAT0 + 0.25 * (j + 1))) - math.sin(math.radians(LAT0 + 0.25 * j)))
            for j in range(2 * NY) for _ in range(2 * NX)]
    write_nc3(path, [("nyp", nyp), ("nxp", nxp), ("ny", 2 * NY), ("nx", 2 * NX)],
              [("x", ["nyp", "nxp"], "d", {}, x), ("y", ["nyp", "nxp"], "d", {}, y),
               ("area", ["ny", "nx"], "d", {}, area)])


class IcebergsToModel(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        self.hgrid = self.path("hgrid.nc")
        write_hgrid(self.hgrid)

    def path(self, name):
        return os.path.join(self.dir, name)

    def write_csv(self, rows, header="Latitude,Longitude,Area_Mean_km2"):
        with open(self.path("b.csv"), "w", encoding="utf-8") as f:
            f.write(header + "\n" + "".join(",".join(map(str, r)) + "\n" for r in rows))
        return self.path("b.csv")

    def run_tool(self, bergs, *options):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            tool.main([bergs, self.hgrid, self.path("o.nc"), *options])
        nc = NC3(self.path("o.nc"))
        self.assertEqual(nc.shape("berg_lambda"), [1, NY, NX])
        return nc.read("berg_lambda"), out.getvalue()

    def cell(self, lat, lon):
        return int((lat - LAT0) / 0.5) * NX + int((lon % 360.0 - LON0) / 1.0)

    def test_places_and_sums(self):
        # every point of a cell counts for that cell, on both sides of the dateline and in either longitude range
        rows = [(-71.99, 170.01, 1.0), (-71.51, 170.99, 4.0), (-68.3, -179.9, 0.25), (-68.4, 180.2, 0.25),
                (-60.0, 180.0, 9.0), (-70.0, 100.0, 9.0)]
        lam, text = self.run_tool(self.write_csv(rows))
        area = tool.cell_areas(self.hgrid, NX, NY)
        k1, k2 = self.cell(-71.99, 170.01), self.cell(-68.3, 180.1)
        w = [2.0e3 * math.sqrt(r[2] / math.pi) for r in rows]
        self.assertAlmostEqual(lam[k1] * area[k1], w[0] + w[1], places=6)
        self.assertAlmostEqual(lam[k2] * area[k2], w[2] + w[3], places=6)
        self.assertEqual(sum(v > 0.0 for v in lam), 2)
        self.assertIn("outside the domain: 2", text)

    def test_nearest_is_the_containing_cell(self):
        rows = [(LAT0 + 0.5 * NY * f, LON0 + NX * ((n * 0.618034) % 1.0), 1.0)
                for n, f in enumerate([(m * 0.754878) % 1.0 for m in range(1, 400)])]
        lam, _ = self.run_tool(self.write_csv(rows))
        want = {self.cell(la, lo) for la, lo, _ in rows}
        self.assertEqual({k for k, v in enumerate(lam) if v > 0.0}, want)

    def test_geopackage_equals_csv(self):
        rows = [(-71.2, 175.5, 2.0), (-69.1, 183.2, 0.02)]
        gpkg = self.path("b.gpkg")
        con = sqlite3.connect(gpkg)
        con.execute("CREATE TABLE gpkg_contents (table_name TEXT, data_type TEXT)")
        con.execute("INSERT INTO gpkg_contents VALUES ('bergs', 'features')")
        con.execute('CREATE TABLE bergs (fid INTEGER, geom BLOB, "Latitude" REAL, "Longitude" REAL, "Area_Mean_km2" REAL)')
        con.executemany("INSERT INTO bergs VALUES (1, x'00', ?, ?, ?)", rows)
        con.commit()
        con.close()
        a, _ = self.run_tool(gpkg)
        b, _ = self.run_tool(self.write_csv(rows))
        self.assertEqual(a, b)
        with self.assertRaises(SystemExit):
            self.run_tool(gpkg, "--lat-col", "lat")

    def test_width_column_land_and_calibration(self):
        rows = [(-71.2, 175.5, 9000.0), (-69.1, 183.2, 7000.0), (-69.1, 190.2, 5000.0), (-70.1, 190.2, 20000.0)]
        depth = [500.0] * (NX * NY)
        depth[self.cell(-70.1, 190.2)] = 0.0
        write_nc3(self.path("d.nc"), [("y", NY), ("x", NX)], [("depth", ["y", "x"], "d", {}, depth)])
        path = self.write_csv(rows, "Latitude,Longitude,w")
        lam, text = self.run_tool(path, "--width-col", "w", "--depth", self.path("d.nc"), "--target-cells", "2",
                                  "--berg-block", "0.1")
        area = tool.cell_areas(self.hgrid, NX, NY)
        k = self.cell(-71.2, 175.5)
        self.assertAlmostEqual(lam[k] * area[k], 9000.0, places=6)
        self.assertIn("of them on model land: 1", text)
        block = float(text.split("stops 2 cells:")[1].split()[0])
        frac = [lam[self.cell(la, lo)] * math.sqrt(area[self.cell(la, lo)]) for la, lo, _ in rows[:3]]
        self.assertTrue(frac[0] > block > frac[2] and frac[1] > block)

    def test_refuses_bad_records(self):
        for row in ((-95.0, 0.0, 1.0), (-70.0, 0.0, 0.0), (-70.0, 0.0, "nan"), (-70.0, "", 1.0)):
            with self.assertRaises(SystemExit):
                self.run_tool(self.write_csv([row]))


if __name__ == "__main__":
    unittest.main()
