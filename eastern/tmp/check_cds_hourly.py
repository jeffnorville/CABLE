"""Offline checks of request planning, flux conversions and notebook dry run."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
import pandas as pd
import cds_hourly_forcing as helper


class ForcingChecks(unittest.TestCase):
    def test_precipitation_packing_and_invalid_data(self):
        idx = pd.date_range("2023-01-01", periods=3, freq="h")
        tp = pd.Series([-0.000033, 0.00002, 1.], index=idx)
        sf = pd.Series([0., 0.00003, 0.2], index=idx)
        with self.assertWarns(RuntimeWarning):
            total, snow, audit = helper.clean_precipitation(tp, sf)
        np.testing.assert_allclose(total, [0., 0.00002, 1.])
        np.testing.assert_allclose(snow, [0., 0.00002, 0.2])
        self.assertEqual(audit["negative_tp_hours"], 1)
        self.assertEqual(audit["snowfall_capped_hours"], 1)
        self.assertAlmostEqual(audit["tp_correction_mm"], 0.000033)
        for bad_tp, bad_sf in [(tp - 0.1, sf), (tp, sf - 0.1), (tp, sf + 0.1)]:
            with self.assertRaises(ValueError):
                helper.clean_precipitation(bad_tp, bad_sf)

    def test_leap_day_and_padding(self):
        jobs = helper.request_plan("2024-02-01", "2024-03-01", [28.27, 46.89, 26.83, 48.51])
        flux = [j for j in jobs if j["group"] == "fluxes"]
        self.assertEqual([len(j["request"]["day"]) for j in flux], [1, 29, 1])
        self.assertEqual(flux[0]["request"]["day"], ["31"])
        self.assertEqual(len(flux[1]["request"]["time"]), 24)
        self.assertNotEqual(jobs[0]["filename"], helper.request_plan(
            "2024-02-01", "2024-03-01", [28.3, 46.8, 26.8, 48.5])[0]["filename"])

    def test_midnight_reset_sign_and_gap(self):
        time = pd.date_range("2023-12-31T22:00", periods=5, freq="h")
        raw = pd.Series([22., 23., 24., 1., 2.], index=time)
        np.testing.assert_allclose(helper.hourly_increments(raw).iloc[1:], 1.)
        np.testing.assert_allclose(helper.hourly_increments(-raw).iloc[1:], -1.)
        gap = raw.drop(time[1])
        self.assertTrue(np.isnan(helper.hourly_increments(gap).loc[time[2]]))
        self.assertEqual(helper.hourly_increments(gap).loc[time[3]], 1.)

    def test_derived_forcing_and_coverage(self):
        time = pd.date_range("2022-12-31", "2023-01-04", freq="h")
        step = np.where(time.hour == 0, 24, time.hour)
        raw = pd.DataFrame({"t2m": 300., "d2m": 280., "sp": 100000.,
                            "u10": 3., "v10": 4., "ssrd": step * 3600. * 100.,
                            "strd": step * 3600. * 300., "tp": step * 0.001,
                            "sf": step * 0., "e": step * -0.0002,
                            "pev": step * -0.0003}, index=time)
        units = {"t2m": "K", "d2m": "K", "sp": "Pa", "u10": "m s**-1",
                 "v10": "m s**-1", "ssrd": "J m**-2", "strd": "J m**-2",
                 "tp": "m", "sf": "m", "e": "m", "pev": "m"}
        out = helper.prepare_hourly(raw, units, "2023-01-01", "2023-01-04")
        self.assertEqual(len(out), 72)
        self.assertEqual(out.index[-1], pd.Timestamp("2023-01-04"))
        np.testing.assert_allclose(out.SWdown_Wm2, 100.)
        np.testing.assert_allclose(out.LWdown_Wm2, 300.)
        np.testing.assert_allclose(out.Wind_10m_ms, 5.)
        np.testing.assert_allclose(out.Rainf_mms, 1 / 3600.)
        np.testing.assert_allclose(out.ERA5Land_ET_mm_hour, 0.2)
        self.assertAlmostEqual(out.Qair_kgkg.iloc[0], 0.006187, places=5)
        with self.assertRaises(ValueError):
            helper.prepare_hourly(raw.drop(pd.Timestamp("2023-01-02T12:00")), units,
                                  "2023-01-01", "2023-01-04")
        with self.assertRaises(ValueError):
            helper.prepare_hourly(raw, {**units, "ssrd": "W m-2"},
                                  "2023-01-01", "2023-01-04")

    def test_resumable_download_and_error_page(self):
        class Client:
            count = 0
            def retrieve(self, dataset, request, target):
                self.count += 1
                Path(target).write_bytes(b"CDF\x01" + b"synthetic container" * 10)
        client = Client()
        jobs = helper.request_plan("2023-01-01", "2023-01-04", [28.27, 46.89, 26.83, 48.51])
        with tempfile.TemporaryDirectory(dir=ROOT / "tmp") as folder:
            helper.retrieve_jobs(jobs[:1], folder, client)
            helper.retrieve_jobs(jobs[:1], folder, client)
            self.assertEqual(client.count, 1)
            bad = Path(folder) / "error.nc"
            bad.write_text("<html>403 forbidden</html>")
            self.assertFalse(helper.valid_container(bad))

    def test_real_netcdf_and_zip_reader(self):
        import xarray as xr
        import zipfile
        time = pd.date_range('2022-12-31', '2023-01-04', freq='h')
        step = np.where(time.hour == 0, 24, time.hour)
        values = {'t2m':(np.full(len(time),300.),'K'),
                  'd2m':(np.full(len(time),280.),'K'),
                  'sp':(np.full(len(time),100000.),'Pa'),
                  'u10':(np.full(len(time),3.),'m s**-1'),
                  'v10':(np.full(len(time),4.),'m s**-1'),
                  'ssrd':(step*3600.*100.,'J m**-2'),
                  'strd':(step*3600.*300.,'J m**-2'),
                  'tp':(step*0.001,'m'),'sf':(step*0.,'m'),
                  'e':(step*-0.0002,'m'),'pev':(step*-0.0003,'m')}
        data={k:(('valid_time','latitude','longitude'),
                  np.broadcast_to(a[:,None,None],(len(time),2,2)),{'units':u})
              for k,(a,u) in values.items()}
        ds=xr.Dataset(data,coords={'valid_time':time,'latitude':[27.6,27.5],
                                   'longitude':[47.6,47.7]})
        with tempfile.TemporaryDirectory(dir=ROOT/'tmp') as folder:
            path=Path(folder)/'synthetic.nc'
            ds.to_netcdf(path,engine='netcdf4')
            self.assertTrue(helper.valid_container(path))
            frame,meta=helper.read_point([path],47.6996882,27.5511501)
            self.assertEqual(meta['grid_longitude'],47.7)
            self.assertEqual(meta['grid_latitude'],27.6)
            out=helper.prepare_hourly(frame,meta['units'],'2023-01-01','2023-01-04')
            self.assertEqual(len(out),72)
            np.testing.assert_allclose(out.ERA5Land_ET_mm_hour,0.2)
            archive=Path(folder)/'response.nc'
            with zipfile.ZipFile(archive,'w') as z:
                z.write(path,arcname='nested/data.nc')
            frame_zip,meta_zip=helper.read_point([archive],47.6996882,27.5511501)
            pd.testing.assert_frame_equal(frame,frame_zip)

    def test_notebook_dry_run(self):
        notebook = json.loads((ROOT / "08_qaryat_cds_hourly_cable_tseb.ipynb").read_text())
        namespace = {"__name__": "__main__"}
        for cell in notebook["cells"]:
            if cell["cell_type"] == "code":
                source = cell["source"]
                source = "".join(source) if isinstance(source, list) else source
                source = source.replace('MODE = "production"', 'MODE = "smoke_test"')
                source = source.replace('RUN_CDS_DOWNLOAD = True', 'RUN_CDS_DOWNLOAD = False')
                compile(source, "notebook-cell", "exec")
                exec(source, namespace)
        self.assertFalse(namespace["RUN_CDS_DOWNLOAD"])
        self.assertEqual(len(namespace["jobs"]), 6)
        self.assertEqual(namespace["exported"], [])


if __name__ == "__main__":
    unittest.main()
