#!/usr/bin/env python3
"""Regenerate the two plots offline from the released tables, using bundled D3 and a local browser."""
import argparse
import base64
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
from reproduce_all_numbers import DATA, check_files, noise_curve, read_json, table

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def plot_data():
    s = read_json(next(DATA.glob("*_summary.json")).name)
    rows = table("white_light.csv")
    tracks = []
    for w in s["white"]:
        series = [r for r in rows if (r["visit"],r["detector"]) == (w["visit"],w["detector"])]
        times = [float(r["bjd_tdb"]) for r in series]
        mask = [r["used"] == r["oot"] == "1" for r in series]
        flux = [float(r["observed_ppm"]) for r in series]
        fit = [float(r["fit_ppm"]) for r in series]
        residual = [a-b for a,b in zip(flux,fit)]
        baseline = statistics.median(v for v,keep in zip(flux,mask) if keep)
        bins = defaultdict(list)
        for i,r in enumerate(series):
            if r["used"]=="1":
                hours = (times[i]-w["t0_bjd_tdb"])*24
                bins[math.floor(hours*20)].append((hours,flux[i]-baseline,fit[i]-baseline))
        means = [[statistics.fmean(col) for col in zip(*v)] for _,v in sorted(bins.items())]
        _,allan = noise_curve(residual,times,mask)
        tracks.append(dict(visit=w["visit"], detector=w["detector"], mode=w["mode"], points=means,
                           beta=w["beta"], allan=[[a["minutes"],a["allan_variance_ppm2"]/a["white_ppm"]**2]
                           for a in allan if a["allan_variance_ppm2"] is not None]))
    spec = [r for r in table("transmission_spectra.csv") if r["detector"]!="SOSS"]
    models = s["sensitivity"]["passband_refits"]["NIRSpec_only"]
    bins = []
    for i,r in enumerate(spec):
        group = r["visit"]+"/"+r["detector"]
        bins.append(dict(visit=r["visit"],detector=r["detector"],wave=float(r["wavelength_um"]),
                         depth=float(r["depth_ppm"]),error=float(r["covariance_sigma_ppm"]),
                         grey=models["H0"]["group_offsets_ppm"][group],
                         fit={h:m["fit_ppm"][i] for h,m in models.items()}))
    return dict(name=s["planet"]["pl_name"], bands=s["bands"], tracks=tracks, spec=bins,
                cond=s["sensitivity"]["NIRSpec_conditional_band_tests"],
                direct=[r for r in s["sensitivity"]["local_continuum_time_fits"] if r["variant"]=="primary"],
                instrument=s["consistency_by_instrument"], parity=s["nulls"]["odd_minus_even"],
                visit_parity={v:e["nulls"]["odd_minus_even"] for v,e in s["visit_fits"].items()},
                injections=s["injections"], blank=s["primary_pair_false_positive"])


def local_browser():
    candidates = [os.environ.get("CHROME_PATH"), *(shutil.which(cmd) for cmd in
                  ("chromium","chromium-browser","google-chrome","chrome","msedge"))]
    for var in ("PROGRAMFILES","PROGRAMFILES(X86)","LOCALAPPDATA"):
        if os.environ.get(var):
            candidates.extend(str(Path(os.environ[var])/p) for p in
                              ("Google/Chrome/Application/chrome.exe","Microsoft/Edge/Application/msedge.exe"))
    candidates.extend(("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                       "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge"))
    return next((str(Path(p).resolve()) for p in candidates if p and Path(p).is_file()),None)


def document(data):
    lib = (HERE/"vendor/d3.v7.min.js").read_text(encoding="utf-8")
    plot = (HERE/"figures.js").read_text(encoding="utf-8")
    payload = json.dumps(data,ensure_ascii=True,allow_nan=False)
    return ('<!doctype html><meta charset="utf-8"><title>JWST referee figures</title>'
            '<style>body{background:#101a25;color:#eff4f7;font:16px sans-serif}svg{display:block;max-width:100%;height:auto}'
            'a{color:#61dbc6;display:inline-block;margin:1em}</style><body><main></main>'
            '<script>'+lib+'</script><script>const data='+payload+';\n'+plot+'</script></body>')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--html",type=Path,help="write a self-contained HTML page with PNG download links")
    parser.add_argument("--output-dir",type=Path,help="write both PNGs to this directory")
    args = parser.parse_args()
    check_files()
    data = plot_data()
    html = document(data)
    if args.html:
        args.html.write_text(html,encoding="utf-8")
        return
    browser = local_browser()
    if not browser:
        sys.exit("Use --html figures.html and open that file in a local browser, or set CHROME_PATH.")
    slug = data["name"].lower().replace(" ", "-") + "-jwst"
    full = (args.output_dir or ROOT/"referee_bundle")/"ADVERSARIAL_REFEREE_TESTS.png"
    thumb = (args.output_dir or ROOT/"skydex_finding")/(slug+"-thumb.png")
    with tempfile.TemporaryDirectory(prefix="jwst-figure-") as tmp:
        tmp = Path(tmp)
        page = tmp/"figure.html"
        page.write_text(html,encoding="utf-8")
        cmd = [browser,"--headless","--disable-gpu","--disable-extensions","--disable-background-networking",
               "--no-first-run","--no-default-browser-check","--host-resolver-rules=MAP * ~NOTFOUND",
               "--user-data-dir="+str(tmp/"profile"),"--virtual-time-budget=10000","--dump-dom",page.as_uri()]
        result = subprocess.run(cmd,capture_output=True,timeout=60,check=True)
        for key,path in (("figure",full),("thumb",thumb)):
            if key=="thumb" and not args.output_dir and not path.parent.is_dir():
                continue
            match = re.search(rb'id="download-'+key.encode()+rb'"[^>]+href="data:image/png;base64,([A-Za-z0-9+/=]+)"',result.stdout)
            if not match:
                sys.exit("Browser could not export "+key+". Use --html to inspect the local rendering.")
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(base64.b64decode(match[1],validate=True))
            print(path)


if __name__=="__main__":
    main()
