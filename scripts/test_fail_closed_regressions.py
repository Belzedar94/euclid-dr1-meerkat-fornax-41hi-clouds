#!/usr/bin/env python3
"""Standalone 70-case adversarial fail-closed regression suite for V5 verify_offline.py.

Tests ALL:
- 15 Astra R1 accepted Gate V0 probes (rebound)
- 4 Astra R1 scientific/pixel/MER/ghost attacks (rebound: m85 triplet, MER excess, #41 DES reversal, #41 flag wipe)
- 4 Astra R2 full-verifier false-pass counterexamples (rebound: extra_hidden, extra_nested, extra_mixed, extra_split)
- 13 Astra R2 isolated semantic V0 holes (rebound: all 12 units.py cases + duplicate physical tar member)
- 1 Direct target-pixel selection isolation proof (negating all r <= 10" pixels across all 41 clouds -> delta == 0.0!)
- 33 Locked integrity, anchor, transport, schema, positive-control, pagination & header binding corruptions

Every negative corruption case MUST exit with exact rc == 2; the isolation proof MUST achieve bit-exact 0.0 delta.
"""

import gzip
import hashlib
import importlib.util
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy import ndimage
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while True:
            blk = f.read(65536)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def build_targz_from_dict(members_dict, dst_path):
    bio = io.BytesIO()
    with tarfile.open(fileobj=bio, mode="w", format=tarfile.PAX_FORMAT) as tf:
        for nm in sorted(members_dict.keys()):
            raw = members_dict[nm]
            ti = tarfile.TarInfo(name=nm)
            ti.size = len(raw)
            ti.mtime = 0
            ti.uid = 0
            ti.gid = 0
            ti.mode = 0o644
            tf.addfile(ti, io.BytesIO(raw))
    with open(dst_path, "wb") as fo:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fo, compresslevel=4, mtime=0) as gz:
            gz.write(bio.getvalue())


def read_targz_dict(tar_path):
    out = {}
    with tarfile.open(tar_path, "r:gz") as tf:
        for m in tf.getmembers():
            if m.isfile():
                out[m.name] = tf.extractfile(m).read()
    return out


def write_fz_from_planes(planes, dst_path):
    hdus = [fits.PrimaryHDU()]
    for idx, (arr, hdr) in enumerate(planes):
        h = hdr.copy()
        h.pop("EXTNAME", None)
        d = np.ascontiguousarray(arr)
        hdus.append(fits.CompImageHDU(data=d, header=h, name=f"IMG{idx}",
                                      compression_type="GZIP_2", quantize_level=0, tile_shape=d.shape))
    fits.HDUList(hdus).writeto(dst_path, overwrite=True)


def read_planes(fp):
    out = []
    with fits.open(fp) as h:
        for ext in h:
            if ext.data is not None:
                out.append((np.asarray(ext.data), ext.header.copy()))
    return out


def reseal_inputs_and_anchor(tmp_dir, rel_paths):
    """Update data/inputs_manifest.json for modified files AND re-anchor disposable verify_offline.py."""
    im_p = os.path.join(tmp_dir, "data", "inputs_manifest.json")
    im = json.load(open(im_p, "r", encoding="utf-8"))
    for rel in rel_paths:
        fp = os.path.join(tmp_dir, rel)
        im["files"][rel] = {"bytes": os.path.getsize(fp), "sha256": sha256_file(fp)}
    im["total_bytes"] = sum(v["bytes"] for v in im["files"].values())
    with open(im_p, "w", encoding="utf-8", newline="\n") as f:
        json.dump(im, f, indent=2)
        f.write("\n")
    new_anchor = sha256_file(im_p)
    vp = os.path.join(tmp_dir, "verify_offline.py")
    vtxt = open(vp, "r", encoding="utf-8").read()
    vtxt2 = re.sub(r'TRUSTED_INPUTS_MANIFEST_SHA256 = "[0-9a-f]{64}"',
                   f'TRUSTED_INPUTS_MANIFEST_SHA256 = "{new_anchor}"', vtxt, count=1)
    with open(vp, "w", encoding="utf-8", newline="\n") as f:
        f.write(vtxt2)


def mutate_v0_reanchored(tmp_dir, base_payloads, key, new_bytes=None, mutator=None):
    man_p = os.path.join(tmp_dir, "v0_receipts", "gate_v0_manifest.json")
    man = json.load(open(man_p, "r", encoding="utf-8"))
    target_r = next(r for r in man["receipts"] if r.get("key") == key)
    touched = ["v0_receipts/gate_v0_manifest.json"]
    if new_bytes is not None:
        blobs = dict(base_payloads)
        blobs[target_r["archive_member"]] = new_bytes
        arc_p = os.path.join(tmp_dir, "v0_receipts", man["payload_archive"])
        build_targz_from_dict(blobs, arc_p)
        man["payload_archive_bytes"] = os.path.getsize(arc_p)
        man["payload_archive_sha256"] = sha256_file(arc_p)
        target_r["raw_bytes"] = len(new_bytes)
        target_r["raw_sha256"] = sha256_bytes(new_bytes)
        touched.append("v0_receipts/" + man["payload_archive"])
    if mutator is not None:
        mutator(man, target_r)
    with open(man_p, "w", encoding="utf-8", newline="\n") as f:
        json.dump(man, f, indent=2)
        f.write("\n")
    reseal_inputs_and_anchor(tmp_dir, touched)


def run_verifier(tmp_dir):
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["PYTHONHASHSEED"] = "0"
    p = subprocess.run(
        [sys.executable, "-B", "-W", "error::RuntimeWarning", os.path.join(tmp_dir, "verify_offline.py")],
        capture_output=True, text=True, env=env, cwd=tmp_dir,
    )
    return p.returncode, p.stdout, p.stderr


def main():
    bundle_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tmp_root = os.environ.get("TEST_TMP_BASE") or None
    if tmp_root:
        os.makedirs(tmp_root, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="mfs6_v5_fc_", dir=tmp_root) as tmp_dir:
        shutil.copy2(os.path.join(bundle_dir, "verify_offline.py"), os.path.join(tmp_dir, "verify_offline.py"))
        shutil.copytree(os.path.join(bundle_dir, "data"), os.path.join(tmp_dir, "data"))
        shutil.copytree(os.path.join(bundle_dir, "v0_receipts"), os.path.join(tmp_dir, "v0_receipts"))

        base_payloads = read_targz_dict(os.path.join(tmp_dir, "v0_receipts", "v0_raw_payloads.tar.gz"))
        base_nested = read_targz_dict(os.path.join(tmp_dir, "v0_receipts", "zenodo_nested_members.tar.gz"))

        backups = {}

        def snap(rel):
            p = os.path.join(tmp_dir, rel)
            if rel not in backups:
                backups[rel] = open(p, "rb").read()
            return backups[rel]

        def restore_all():
            for rel, b in backups.items():
                with open(os.path.join(tmp_dir, rel), "wb") as f:
                    f.write(b)

        for core_rel in ("verify_offline.py", "data/inputs_manifest.json",
                         "v0_receipts/gate_v0_manifest.json", "v0_receipts/v0_raw_payloads.tar.gz",
                         "v0_receipts/zenodo_nested_members.tar.gz"):
            snap(core_rel)

        # === DIRECT SELECTION-PIXEL ISOLATION TEST (Case 37: bit-exact delta == 0.0!) ===
        spec_v = importlib.util.spec_from_file_location("v3_mod", os.path.join(tmp_dir, "verify_offline.py"))
        v3_mod = importlib.util.module_from_spec(spec_v)
        spec_v.loader.exec_module(v3_mod)
        acq_clean = json.load(open(os.path.join(tmp_dir, "data", "euclid_ls10_acquisition_index.json"), encoding="utf-8"))
        max_de10, max_de5, max_dou = 0.0, 0.0, 0.0
        for rec in acq_clean["clouds"]:
            if not rec["euclid_covered"]:
                continue
            pl = read_planes(os.path.join(tmp_dir, "data", rec["vis_file"]))
            img = pl[0][0].astype(np.float64)
            wcs = WCS(pl[0][1])
            cx, cy = [float(x) for x in wcs.world_to_pixel_values(rec["ra_deg"], rec["dec_deg"])]
            ps = float(np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600.0)
            m0 = v3_mod.measure_cutout_target_blind(img, cx, cy, ps, 24.5)
            ny, nx = img.shape
            yy, xx = np.mgrid[0:ny, 0:nx]
            img_neg = np.where((np.hypot(xx - cx, yy - cy) * ps) <= 10.0, -img, img)
            m1 = v3_mod.measure_cutout_target_blind(img_neg, cx, cy, ps, 24.5)
            max_de10 = max(max_de10, abs(m1["err_10as"] - m0["err_10as"]))
            max_de5 = max(max_de5, abs(m1["err_5as"] - m0["err_5as"]))
            max_dou = max(max_dou, abs(m1["offsource_unmasked_frac"] - m0["offsource_unmasked_frac"]))
        iso_ok = (max_de10 == 0.0 and max_de5 == 0.0 and max_dou == 0.0)
        print(f"  [{'PASS' if iso_ok else 'FAIL'} iso] 37_r2_leak_r10_negate_all41_clouds          -> max_d_err10={max_de10:.1e}, max_d_err5={max_de5:.1e}, max_d_off={max_dou:.1e}", flush=True)
        if not iso_ok:
            sys.stderr.write("Target-pixel selection isolation failed!\n")
            sys.exit(1)

        cases = []

        # === GROUP A: ALL 15 ASTRA R1 ACCEPTED GATE V0 PROBES (REBOUND) ===
        cases.append(("01_r1_simbad_misdirect_select1", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "simbad_cloud41_60as",
            mutator=lambda m, r: r.__setitem__("url", "https://simbad.cfa.harvard.edu/?QUERY=SELECT+1"))))
        cases.append(("02_r1_simbad_wrong_schema", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "simbad_cloud41_60as", new_bytes=b"main_id\n")))
        cases.append(("03_r1_simbad_posctrl_spoof", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "simbad_posctrl_fornax",
            new_bytes=b'main_id,otype,ra,dec\n"FAKE NGC  1365","G",0.0,0.0\n"FAKE NGC  1427A","G",0.0,0.0\n')))
        cases.append(("04_r1_ned_redshift_relabel_role", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_cloud41_60as",
            new_bytes=b"prefname,ra,dec,z\nNGC 1365,53.844167,-36.579167,0.005\n",
            mutator=lambda m, r: r.__setitem__("role", "other"))))
        cases.append(("05_r1_vizier_query_status_overflow", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "vizier_su2021_fds",
            new_bytes=base_payloads["vizier_su2021_fds.tsv"] + b"\n#INFO\tQUERY_STATUS=OVERFLOW\n")))
        cases.append(("06_r1_arxiv_no_atom_error_xml", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "arxiv_meerkat_fornax_euclid", new_bytes=b"<error>search failed</error>")))
        cases.append(("07_r1_arxiv_truncated_1024", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "arxiv_meerkat_fornax_euclid",
            new_bytes=base_payloads["arxiv_meerkat_fornax_euclid.xml"].replace(b"totalResults>0", b"totalResults>1024"))))
        cases.append(("08_r1_crossref_missing_items_page", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "crossref_mfs_euclid",
            new_bytes=b'{"status":"ok","message":{"total-results":789}}')))
        cases.append(("09_r1_datacite_truncated_meta15", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "datacite_fornax_hi_euclid",
            new_bytes=b'{"data":[],"meta":{"total":15}}')))

        def c10_nested_hit():
            nb = dict(base_nested)
            fk = sorted(nb.keys())[0]
            nb[fk] = nb[fk] + b"\nEuclid DR1 MeerKAT Fornax starless HI clouds arXiv:2511.15795\n"
            np_tar = os.path.join(tmp_dir, "v0_receipts", "zenodo_nested_members.tar.gz")
            build_targz_from_dict(nb, np_tar)
            n_sha = sha256_file(np_tar)
            aj = json.loads(base_payloads["zenodo_nested_archive_audit.json"].decode("utf-8"))
            aj["archive_sha256"] = n_sha; aj["archive_bytes"] = os.path.getsize(np_tar)
            for mr in aj["sealed_members"]:
                if mr["archive_member"] == fk:
                    mr["member_bytes"] = len(nb[fk]); mr["member_sha256"] = sha256_bytes(nb[fk])
            mp = os.path.join(tmp_dir, "v0_receipts", "gate_v0_manifest.json")
            m = json.load(open(mp, encoding="utf-8"))
            m["nested_archive_sha256"] = n_sha; m["nested_archive_bytes"] = os.path.getsize(np_tar)
            json.dump(m, open(mp, "w", encoding="utf-8", newline="\n"), indent=2)
            mutate_v0_reanchored(tmp_dir, base_payloads, "zenodo_nested_archive_audit", new_bytes=json.dumps(aj, indent=2).encode("utf-8"))
            reseal_inputs_and_anchor(tmp_dir, ["v0_receipts/zenodo_nested_members.tar.gz"])
        cases.append(("10_r1_zenodo_nested_member_hit", c10_nested_hit))

        cases.append(("11_r1_skydex_p2_empty", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "skydex_github_open_prs_p2", new_bytes=b"[]")))
        cases.append(("12_r1_skydex_p2_duplicate_of_p1", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "skydex_github_open_prs_p2",
            new_bytes=base_payloads["skydex_github_open_prs_p1.json"])))

        def c13_bogus_sha():
            aj = json.loads(base_payloads["skydex_upstream_main_audit.json"].decode("utf-8"))
            aj["upstream_main_commit"] = "0" * 40
            mutate_v0_reanchored(tmp_dir, base_payloads, "skydex_upstream_main_audit",
                                 new_bytes=json.dumps(aj, indent=2).encode("utf-8"),
                                 mutator=lambda m, r: r.__setitem__("url", "https://github.com/macrogrants/skydex/tree/" + ("0" * 40)))
        cases.append(("13_r1_skydex_bogus_allzero_sha", c13_bogus_sha))
        cases.append(("14_r1_conf_eas2026_challenge", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "conf_eas2026_program",
            new_bytes=b"<html>Access denied EAS 2026" + (b" " * 12000) + b"</html>")))
        cases.append(("15_r1_skydex_search_exact_id", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "skydex_github_search_meerkat_fornax",
            new_bytes=b'{"incomplete_results":false,"total_count":1,"items":[{"title":"2511.15795 44 clouds Euclid DR1 03:35:22.6"}]}')))

        # === GROUP B: ALL 4 ASTRA R1 SCIENTIFIC / PIXEL / MER / GHOST COUNTEREXAMPLES (REBOUND) ===
        def c16_m85_triplet():
            acq = json.load(open(os.path.join(tmp_dir, "data", "euclid_ls10_acquisition_index.json"), encoding="utf-8"))
            touched = []
            for rec in acq["clouds"]:
                if not rec["euclid_covered"]:
                    continue
                ra, dec = rec["ra_deg"], rec["dec_deg"]
                rel_v = "data/" + rec["vis_file"]; snap(rel_v)
                vp = os.path.join(tmp_dir, rel_v)
                pl = read_planes(vp)
                arr, hdr = pl[0][0].astype(np.float64), pl[0][1]
                w = WCS(hdr)
                cx, cy = [float(x) for x in w.world_to_pixel_values(ra, dec)]
                yy, xx = np.mgrid[0:arr.shape[0], 0:arr.shape[1]]
                rr = np.hypot(xx - cx, yy - cy) * 0.1
                rd = 4.0 / 1.67834699
                tf = 10.0 ** (-0.4 * (23.032 - 24.5))
                mod = ndimage.gaussian_filter((tf / (2.0 * math.pi * (rd / 0.1) ** 2)) * np.exp(-rr / rd), sigma=(0.18 / 2.35482) / 0.1)
                valid = np.isfinite(arr) & (arr != 0.0)
                write_fz_from_planes([(np.where(valid, arr + mod, arr).astype(np.float32), hdr)], vp)
                touched.append(rel_v)

                rel_l = "data/" + rec["ls_invvar_file"]; snap(rel_l)
                lp = os.path.join(tmp_dir, rel_l)
                pll = read_planes(lp)
                limg, lhdr0 = pll[0][0].astype(np.float64), pll[0][1]
                linv, lhdr1 = pll[1][0].astype(np.float32), pll[1][1]
                lw = WCS(lhdr0).celestial
                lx, ly = [float(x) for x in lw.world_to_pixel_values(ra, dec)]
                yyl, xxl = np.mgrid[0:limg.shape[1], 0:limg.shape[2]]
                rrl = np.hypot(xxl - lx, yyl - ly) * 0.262
                tfl = 10.0 ** (-0.4 * (23.032 - 22.5))
                modl = ndimage.gaussian_filter((tfl / (2.0 * math.pi * (rd / 0.262) ** 2)) * np.exp(-rrl / rd), sigma=(1.15 / 2.35482) / 0.262)
                for bi in (0, 1):
                    limg[bi] = np.where(np.isfinite(limg[bi]), limg[bi] + modl, limg[bi])
                write_fz_from_planes([(limg.astype(np.float32), lhdr0), (linv, lhdr1)], lp)
                touched.append(rel_l)
            reseal_inputs_and_anchor(tmp_dir, touched)
        cases.append(("16_r1_sci_m85_triplet_galaxies_non_null", c16_m85_triplet))

        def c17_mer_excess():
            rel = "data/euclid_dr1_mer_phz_clouds_35as.csv"; snap(rel)
            mp = os.path.join(tmp_dir, rel)
            df = pd.read_csv(mp, dtype={"object_id": str})
            m = df["sep_arcsec"] < 10.0
            df.loc[m, "flux_vis_2fwhm_aper"] = 1.0
            df.loc[m, "fluxerr_vis_2fwhm_aper"] = 0.04
            df.loc[m, "spurious_prob"] = 0.0
            df.loc[m, "det_quality_flag"] = 0
            df.loc[m, "point_like_prob"] = 0.99
            df.to_csv(mp, index=False, lineterminator="\n")
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("17_r1_sci_mer_323plus_cluster_excess", c17_mer_excess))

        def c18_fake_ghost_reversal():
            touched = []
            for b in ("r", "i"):
                rel = f"data/cloud41_8band/c41_DECAM_{b}.fits.fz"; snap(rel)
                fp = os.path.join(tmp_dir, rel)
                pl = read_planes(fp)
                arr, hdr = pl[0][0].astype(np.float64), pl[0][1]
                w = WCS(hdr)
                bx, by = [float(x) for x in w.world_to_pixel_values(53.841805, -36.578311)]
                yy, xx = np.mgrid[0:arr.shape[0], 0:arr.shape[1]]
                disk = (np.hypot(xx - bx, yy - by) * 0.1) <= 6.0
                tf = 10.0 ** (-0.4 * (21.065 - 30.0))
                mod = ndimage.gaussian_filter(disk.astype(np.float64) * (tf / float(disk.sum())), sigma=(1.0 / 2.35482) / 0.1)
                write_fz_from_planes([((arr + mod).astype(np.float32), hdr)], fp)
                touched.append(rel)
            reseal_inputs_and_anchor(tmp_dir, touched)
        cases.append(("18_r1_sci_fake_ghost_des_ri_21p065", c18_fake_ghost_reversal))

        def c19_c41_wipe_flag():
            rel = "data/euclid_vis_flag/mfs_c41_vis_flag.fits.gz"; snap(rel)
            fp = os.path.join(tmp_dir, rel)
            pl = read_planes(fp)
            arr, hdr = pl[0][0].astype(np.int32) & (~32), pl[0][1]
            hdr.pop("EXTNAME", None)
            bio = io.BytesIO()
            fits.PrimaryHDU(data=arr, header=hdr).writeto(bio, overwrite=True)
            with open(fp, "wb") as fo:
                with gzip.GzipFile(filename="", mode="wb", fileobj=fo, compresslevel=4, mtime=0) as gz:
                    gz.write(bio.getvalue())
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("19_r1_sci_c41_wipe_vis_flag_bit5", c19_c41_wipe_flag))

        # === GROUP C: ALL 4 ASTRA R2 FULL-VERIFIER FALSE-PASS COUNTEREXAMPLES (REBOUND!) ===
        def c20_extra_hidden():
            rel = "data/euclid_dr1_mer_phz_clouds_35as.csv"; snap(rel)
            mp = os.path.join(tmp_dir, rel)
            df = pd.read_csv(mp, dtype={"object_id": str})
            m = (df["sep_arcsec"] < 10.0) & (df["cloud_id"] != 36)
            df.loc[m, "flux_vis_2fwhm_aper"] = 1.0
            df.loc[m, "fluxerr_vis_2fwhm_aper"] = 0.04
            df.loc[m, "spurious_prob"] = 0.0
            df.loc[m, "det_quality_flag"] = 0
            df.loc[m, "point_like_prob"] = 0.99
            df.loc[m, "sep_arcsec"] = 12.0  # Hide excess in unused radial gap!
            df.to_csv(mp, index=False, lineterminator="\n")
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("20_r2_extra_hidden_mer_sep12_bypass", c20_extra_hidden))

        def c21_extra_nested():
            nb = dict(base_nested)
            aj = json.loads(base_payloads["zenodo_nested_archive_audit.json"].decode("utf-8"))
            z = aj["sealed_members"]
            k0 = z[0]["archive_member"]
            nb[k0] = nb[k0] + b"\n2511.15795 MeerKAT Fornax HI clouds in Euclid DR1\n"
            np_tar = os.path.join(tmp_dir, "v0_receipts", "zenodo_nested_members.tar.gz")
            build_targz_from_dict(nb, np_tar)
            n_sha = sha256_file(np_tar)
            aj["archive_sha256"] = n_sha; aj["archive_bytes"] = os.path.getsize(np_tar)
            z[0] = dict(z[1])  # Duplicate row 2 to skip scanning row 0!
            mp = os.path.join(tmp_dir, "v0_receipts", "gate_v0_manifest.json")
            m = json.load(open(mp, encoding="utf-8"))
            m["nested_archive_sha256"] = n_sha; m["nested_archive_bytes"] = os.path.getsize(np_tar)
            json.dump(m, open(mp, "w", encoding="utf-8", newline="\n"), indent=2)
            mutate_v0_reanchored(tmp_dir, base_payloads, "zenodo_nested_archive_audit", new_bytes=json.dumps(aj, indent=2).encode("utf-8"))
            reseal_inputs_and_anchor(tmp_dir, ["v0_receipts/zenodo_nested_members.tar.gz"])
        cases.append(("21_r2_extra_nested_duplicate_row_skip", c21_extra_nested))

        def c22_extra_mixed():
            mutate_v0_reanchored(tmp_dir, base_payloads, "simbad_cloud41_60as",
                                 mutator=lambda m, r: r.__setitem__("url", "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?QUERY=SELECT+53.844%2C-36.579"))
        cases.append(("22_r2_extra_mixed_simbad_const_select", c22_extra_mixed))

        def c23_extra_split():
            rel_e = "data/cloud41_exposures_manifest.json"; snap(rel_e)
            ep = os.path.join(tmp_dir, rel_e)
            em = json.load(open(ep, encoding="utf-8"))
            for er in em["exposures"]:
                if er["exptime_s"] > 500:
                    er["file"] = em["exposures"][0]["file"]
            json.dump(em, open(ep, "w", encoding="utf-8", newline="\n"), indent=2)
            reseal_inputs_and_anchor(tmp_dir, [rel_e])
        cases.append(("23_r2_extra_split_4x_copied_exposure", c23_extra_split))

        # === GROUP D: ALL 12 ASTRA R2 UNITS.PY HOLES + DUPLICATE PHYSICAL TAR + DUPLICATE FRESH FIELD + WRONG.FITS (13 CASES) ===
        def c24_dup_fresh():
            rel = "data/euclid_fresh_sky_index.json"; snap(rel)
            fp = os.path.join(tmp_dir, rel)
            j = json.load(open(fp, encoding="utf-8"))
            j["fields"][0] = dict(j["fields"][1])
            json.dump(j, open(fp, "w", encoding="utf-8", newline="\n"), indent=2)
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("24_r2_extra_split_duplicate_fresh_field", c24_dup_fresh))

        def c25_pr201():
            p3 = json.loads(base_payloads["skydex_github_open_prs_p3.json"].decode("utf-8"))
            mutate_v0_reanchored(tmp_dir, base_payloads, "skydex_github_open_prs_p3", new_bytes=json.dumps(p3[:-1]).encode("utf-8"))
        cases.append(("25_r2_unit_pr201_drop_last_open_pr", c25_pr201))

        def c26_pr_spoof_head():
            p3 = json.loads(base_payloads["skydex_github_open_prs_p3.json"].decode("utf-8"))
            p3[0] = dict(p3[0], head=dict(p3[0]["head"], sha="0" * 40))
            mutate_v0_reanchored(tmp_dir, base_payloads, "skydex_github_open_prs_p3", new_bytes=json.dumps(p3).encode("utf-8"))
        cases.append(("26_r2_unit_pr_spoof_zero_head_sha", c26_pr_spoof_head))

        cases.append(("27_r2_unit_ned500_truncation", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_all44_60as",
            new_bytes=b"\n".join(base_payloads["ned_all44_60as.csv"].splitlines()[:501]) + b"\n")))

        def c28_ned_repeat():
            lines = base_payloads["ned_all44_60as.csv"].splitlines()
            mutate_v0_reanchored(tmp_dir, base_payloads, "ned_all44_60as",
                                 new_bytes=lines[0] + b"\n" + (lines[1] + b"\n") * 820)
        cases.append(("28_r2_unit_ned_44_to_1_repeated_row", c28_ned_repeat))

        cases.append(("29_r2_unit_ned_blank_cloud41", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_cloud41_60as",
            new_bytes=base_payloads["ned_cloud41_60as.csv"].splitlines()[0] + b"\n")))

        def c30_zen_wrong_parent():
            aj = json.loads(base_payloads["zenodo_nested_archive_audit.json"].decode("utf-8"))
            aj["sealed_members"][0] = dict(aj["sealed_members"][0], record_id="999999999", parent_md5="a" * 32)
            mutate_v0_reanchored(tmp_dir, base_payloads, "zenodo_nested_archive_audit", new_bytes=json.dumps(aj, indent=2).encode("utf-8"))
        cases.append(("30_r2_unit_zenodo_invented_parent_record", c30_zen_wrong_parent))

        cases.append(("31_r2_unit_datacite_spoof_note_j0139", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "datacite_posctrl_fastj0139",
            new_bytes=b'{"data":[{"note":"J0139"}],"meta":{"total":1}}')))

        cases.append(("32_r2_unit_ned_swap_ngc1365_dec_m85", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_posctrl_ngc1365",
            new_bytes=base_payloads["ned_posctrl_ngc1365.csv"].replace(b"-36.14", b"-85.14"))))

        cases.append(("33_r2_unit_arxiv_hidden_hit_no_fornax", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "arxiv_cloud41_coords",
            new_bytes=base_payloads["arxiv_cloud41_coords.xml"].replace(b"<title>", b"<title>Euclid DR1 2511.15795 44 clouds ", 2))))

        cases.append(("34_r2_unit_eas2026_id_hit_no_fornax", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "conf_eas2026_program",
            new_bytes=base_payloads["conf_eas2026_program.html"] + b"<p>Euclid DR1 on the 44 clouds of Kleiner et al. arXiv:2511.15795, J033522.6-363445</p>")))

        cases.append(("35_r2_unit_datacite_id_hit_no_fornax", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "datacite_fornax_hi_euclid",
            new_bytes=b'{"data":[{"id":"10.0000/fake","attributes":{"titles":[{"title":"Euclid DR1 for all 44 H I clouds of Kleiner et al. (2511.15795)"}]}}],"meta":{"total":1}}')))

        cases.append(("36_r2_unit_zenodo_spoof_note_fashi", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "zenodo_posctrl_fashi",
            new_bytes=b'{"hits":{"hits":[{"note":"FASHI"}],"total":1}}')))

        # === GROUP F: 33 LOCKED INTEGRITY, ANCHOR, TRANSPORT, SCHEMA, CONTROLS & HEADER BINDING CASES ===
        def c38_wrong_vis_src():
            rel = "data/euclid_ls10_acquisition_index.json"; snap(rel)
            fp = os.path.join(tmp_dir, rel)
            j = json.load(open(fp, encoding="utf-8"))
            j["clouds"][0]["vis_source_file"] = "wrong.fits"
            json.dump(j, open(fp, "w", encoding="utf-8", newline="\n"), indent=2)
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("38_r2_extra_split_wrong_vis_source_file", c38_wrong_vis_src))

        def c39_dup_phys_tar():
            # Create tar with two physical entries sharing identical name!
            np_tar = os.path.join(tmp_dir, "v0_receipts", "zenodo_nested_members.tar.gz")
            bio = io.BytesIO()
            with tarfile.open(fileobj=bio, mode="w", format=tarfile.PAX_FORMAT) as tf:
                ks = sorted(base_nested.keys())
                for nm in ks + [ks[0]]:
                    raw = base_nested[nm]
                    ti = tarfile.TarInfo(name=nm); ti.size = len(raw); ti.mtime = 0; ti.mode = 0o644
                    tf.addfile(ti, io.BytesIO(raw))
            with open(np_tar, "wb") as fo:
                with gzip.GzipFile(filename="", mode="wb", fileobj=fo, compresslevel=4, mtime=0) as gz:
                    gz.write(bio.getvalue())
            n_sha = sha256_file(np_tar)
            mp = os.path.join(tmp_dir, "v0_receipts", "gate_v0_manifest.json")
            m = json.load(open(mp, encoding="utf-8"))
            m["nested_archive_sha256"] = n_sha; m["nested_archive_bytes"] = os.path.getsize(np_tar)
            json.dump(m, open(mp, "w", encoding="utf-8", newline="\n"), indent=2)
            reseal_inputs_and_anchor(tmp_dir, ["v0_receipts/zenodo_nested_members.tar.gz", "v0_receipts/gate_v0_manifest.json"])
        cases.append(("39_r2_duplicate_physical_tar_member", c39_dup_phys_tar))

        cases.append(("40_locked_inputs_manifest_tamper", lambda: open(os.path.join(tmp_dir, "data", "inputs_manifest.json"), "ab").write(b"\n")))

        def c41_locked_fits_1bit():
            rel = "data/euclid_vis/mfs_c01_vis.fits.fz"; b = snap(rel)
            arr = bytearray(b); arr[-100] ^= 1
            open(os.path.join(tmp_dir, rel), "wb").write(bytes(arr))
        cases.append(("41_locked_raw_fits_1bit_tamper", c41_locked_fits_1bit))

        cases.append(("42_v0_http_503_simbad", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "simbad_cloud41_60as", mutator=lambda m, r: r.__setitem__("http_status", 503))))
        cases.append(("43_v0_http_429_zenodo", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "zenodo_meerkat_fornax", mutator=lambda m, r: r.__setitem__("http_status", 429))))
        cases.append(("44_v0_missing_required_receipt", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "arxiv_posctrl_kleiner25", mutator=lambda m, r: m["receipts"].remove(r))))

        def c45_tar_sha_mismatch():
            mp = os.path.join(tmp_dir, "v0_receipts", "gate_v0_manifest.json")
            m = json.load(open(mp, encoding="utf-8"))
            m["payload_archive_sha256"] = "f" * 64
            json.dump(m, open(mp, "w", encoding="utf-8", newline="\n"), indent=2)
            reseal_inputs_and_anchor(tmp_dir, ["v0_receipts/gate_v0_manifest.json"])
        cases.append(("45_v0_tar_archive_sha_mismatch", c45_tar_sha_mismatch))

        cases.append(("46_v0_inline_503_simbad_csv", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "simbad_cloud41_60as", new_bytes=b"503 Service Unavailable\n")))
        cases.append(("47_v0_inline_usagefault_ned", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_cloud41_60as", new_bytes=b"prefname,ra,dec,z\nUsageFault\n")))
        cases.append(("48_v0_inline_vizier_query_failed", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "vizier_su2021_fds",
            new_bytes=base_payloads["vizier_su2021_fds.tsv"] + b"\n#INFO\tError=Query failed\n")))
        cases.append(("49_v0_inline_json_status400", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "zenodo_dark_hi_euclid", new_bytes=b'{"status":400,"errors":["bad"]}')))
        cases.append(("50_v0_malformed_xml_arxiv", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "arxiv_meerkat_fornax_euclid", new_bytes=b"<feed><broken>")))
        cases.append(("51_v0_malformed_json_crossref", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "crossref_mfs_euclid", new_bytes=b"{broken")))
        cases.append(("52_v0_simbad_cloud41_collision", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "simbad_cloud41_60as",
            new_bytes=base_payloads["simbad_cloud41_60as.csv"] + b'"FAKE_DWARF","G",53.844,-36.579,1500\n')))
        cases.append(("53_v0_simbad_posctrl_deleted", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "simbad_posctrl_fornax",
            new_bytes=base_payloads["simbad_posctrl_fornax.csv"].replace(b"NGC  1365", b"MISSING  "))))
        cases.append(("54_v0_ned_cloud41_fornax_z_hit", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_cloud41_60as",
            new_bytes=base_payloads["ned_cloud41_60as.csv"] + b'"FAKE_GAL",53.844167,-36.579167,0.005,1\n')))
        cases.append(("55_v0_ned_cloud41_url_swapped_c01", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_cloud41_60as",
            mutator=lambda m, r: r.__setitem__("url", "https://ned.ipac.caltech.edu/tap/sync?QUERY=FROM+objdir+CONTAINS(POINT+53.134+-34.704"))))
        cases.append(("56_v0_ned_all44_fornax_z_lt15as", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_all44_60as",
            new_bytes=base_payloads["ned_all44_60as.csv"] + b'"FAKE_C01",53.134167,-34.704444,0.004,1\n')))
        cases.append(("57_v0_ned_posctrl_deleted", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "ned_posctrl_ngc1365", new_bytes=b"prefname,ra,dec,z,n_crosref\n")))

        def c58_vizier_hit():
            txt = base_payloads["vizier_su2021_fds.tsv"].decode("utf-8")
            hdr = next(l for l in txt.splitlines() if not l.startswith("#") and "\t" in l).split("\t")
            row = ["0"] * len(hdr)
            for i, col in enumerate(hdr):
                if col.strip() in ("_RAJ2000", "RAJ2000"): row[i] = "53.134167"
                elif col.strip() in ("_DEJ2000", "DEJ2000"): row[i] = "-34.704444"
            mutate_v0_reanchored(tmp_dir, base_payloads, "vizier_su2021_fds", new_bytes=(txt + "\n" + "\t".join(row) + "\n").encode("utf-8"))
        cases.append(("58_v0_vizier_coord_collision_lt15as", c58_vizier_hit))

        def c59_vizier_trunc():
            lines = base_payloads["vizier_su2021_fds.tsv"].decode("utf-8").splitlines()
            kept, dn, sh = [], 0, False
            for ln in lines:
                if ln.startswith("#") or not ln.strip(): kept.append(ln)
                elif not sh: sh = True; kept.append(ln)
                elif dn < 5: kept.append(ln); dn += 1
            mutate_v0_reanchored(tmp_dir, base_payloads, "vizier_su2021_fds", new_bytes=("\n".join(kept) + "\n").encode("utf-8"))
        cases.append(("59_v0_vizier_truncated_min_rows", c59_vizier_trunc))

        cases.append(("60_v0_arxiv_target_collision", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "arxiv_meerkat_fornax_euclid",
            new_bytes=base_payloads["arxiv_meerkat_fornax_euclid.xml"].replace(b"totalResults>0", b"totalResults>1").replace(
                b"</feed>", b"<entry><id>http://arxiv.org/abs/2612.99999</id><title>Euclid MFS</title></entry></feed>"))))
        cases.append(("61_v0_arxiv_posctrl_deleted", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "arxiv_posctrl_kleiner25",
            new_bytes=base_payloads["arxiv_posctrl_kleiner25.xml"].replace(b"2511.15795", b"0000.00000"))))
        cases.append(("62_v0_crossref_posctrl_deleted", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "crossref_posctrl_kleiner25",
            new_bytes=base_payloads["crossref_posctrl_kleiner25.json"].replace(b"202556734", b"000000000"))))
        cases.append(("63_v0_datacite_posctrl_empty", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "datacite_posctrl_fastj0139", new_bytes=b'{"data":[],"meta":{"total":0}}')))

        def c64_zen_trunc():
            j = json.loads(base_payloads["zenodo_meerkat_fornax.json"].decode("utf-8"))
            j["hits"]["total"] = 99
            mutate_v0_reanchored(tmp_dir, base_payloads, "zenodo_meerkat_fornax", new_bytes=json.dumps(j).encode("utf-8"))
        cases.append(("64_v0_zenodo_truncated_pagination", c64_zen_trunc))

        def c65_git_sha_mismatch():
            aj = json.loads(base_payloads["skydex_upstream_main_audit.json"].decode("utf-8"))
            fs = "a" * 40; aj["upstream_main_commit"] = fs
            mutate_v0_reanchored(tmp_dir, base_payloads, "skydex_upstream_main_audit",
                                 new_bytes=json.dumps(aj, indent=2).encode("utf-8"),
                                 mutator=lambda m, r: r.__setitem__("url", f"https://github.com/macrogrants/skydex/tree/{fs}"))
        cases.append(("65_v0_skydex_git_sha_inconsistency", c65_git_sha_mismatch))

        cases.append(("66_v0_skydex_pr1693_posctrl_empty", lambda: mutate_v0_reanchored(
            tmp_dir, base_payloads, "skydex_github_posctrl_pr1693",
            new_bytes=b'{"total_count":0,"incomplete_results":false,"items":[]}')))

        def c67_irsa_err():
            rel = "data/irsa_dust_cloud41_vis_ghost.xml"; b = snap(rel)
            open(os.path.join(tmp_dir, rel), "wb").write(b.replace(b'status="ok"', b'status="error"'))
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("67_data_irsa_dust_non_ok", c67_irsa_err))

        def c68_coord_contra():
            rel = "data/euclid_ls10_acquisition_index.json"; b = snap(rel)
            j = json.loads(b.decode("utf-8")); j["clouds"][0]["ra_deg"] += 0.01
            open(os.path.join(tmp_dir, rel), "wb").write(json.dumps(j, indent=2).encode("utf-8"))
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("68_data_coord_contradiction_tex_idx", c68_coord_contra))

        def c69_t2_contam():
            rel = "data/kleiner2025_table2_clouds.tex"; b = snap(rel)
            open(os.path.join(tmp_dir, rel), "wb").write(b"% \\caption{The \\HI detected galaxies.}\n" + b)
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("69_data_table2_contains_table1", c69_t2_contam))

        def c70_tileid_mismatch():
            rel = "data/euclid_ls10_acquisition_index.json"; b = snap(rel)
            j = json.loads(b.decode("utf-8")); j["clouds"][0]["tile_index"] = 123
            open(os.path.join(tmp_dir, rel), "wb").write(json.dumps(j, indent=2).encode("utf-8"))
            reseal_inputs_and_anchor(tmp_dir, [rel])
        cases.append(("70_data_tileid_mismatch", c70_tileid_mismatch))

        # Split fast Stage-1/2 rejections vs full-pipeline scientific cases (run slow ones in parallel!)
        slow_names = {
            "16_r1_sci_m85_triplet_galaxies_non_null",
            "17_r1_sci_mer_323plus_cluster_excess",
            "18_r1_sci_fake_ghost_des_ri_21p065",
            "19_r1_sci_c41_wipe_vis_flag_bit5",
        }
        fast_cases = [(n, f) for n, f in cases if n not in slow_names]
        slow_cases = [(n, f) for n, f in cases if n in slow_names]

        passed = 1  # Case 37 isolation proof passed above
        failed = []
        for name, fn in fast_cases:
            restore_all()
            fn()
            rc, out, err = run_verifier(tmp_dir)
            first_err = (err.strip().splitlines()[0] if err.strip() else "<empty>")[:115]
            if rc == 2:
                passed += 1
                print(f"  [PASS rc=2] {name:44s} -> {first_err}", flush=True)
            else:
                failed.append(name)
                print(f"  [FAIL rc={rc}] {name:44s} -> {first_err}", flush=True)

        slow_dirs = []
        for name, fn in slow_cases:
            restore_all()
            fn()
            sdir = tempfile.mkdtemp(prefix=f"v3sci_{name[:2]}_", dir=tmp_root)
            shutil.copy2(os.path.join(tmp_dir, "verify_offline.py"), os.path.join(sdir, "verify_offline.py"))
            shutil.copytree(os.path.join(tmp_dir, "data"), os.path.join(sdir, "data"))
            shutil.copytree(os.path.join(tmp_dir, "v0_receipts"), os.path.join(sdir, "v0_receipts"))
            slow_dirs.append((name, sdir))

        try:
            with ThreadPoolExecutor(max_workers=2) as ex:
                futs = [(name, ex.submit(run_verifier, sdir)) for name, sdir in slow_dirs]
                for name, fut in futs:
                    rc, out, err = fut.result()
                    first_err = (err.strip().splitlines()[0] if err.strip() else "<empty>")[:115]
                    if rc == 2:
                        passed += 1
                        print(f"  [PASS rc=2] {name:44s} -> {first_err}", flush=True)
                    else:
                        failed.append(name)
                        print(f"  [FAIL rc={rc}] {name:44s} -> {first_err}", flush=True)
        finally:
            for _, sdir in slow_dirs:
                shutil.rmtree(sdir, ignore_errors=True)

        tot = len(cases) + 1
        print(f"\n>>> V5 ADVERSARIAL FAIL-CLOSED & ISOLATION SUMMARY: {passed}/{tot} PASS (all negatives rc==2) <<<", flush=True)
        if failed:
            sys.stderr.write(f"FAILED CASES: {failed}\n")
            sys.exit(1)


if __name__ == "__main__":
    main()
