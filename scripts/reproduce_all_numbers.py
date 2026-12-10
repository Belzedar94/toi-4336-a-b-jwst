#!/usr/bin/env python3
"""Replay the released measurements and control experiments. Python 3.10+ standard library."""
import base64
import csv
import gzip
import hashlib
import json
import math
import statistics
import struct
import sys
import zlib
from collections import defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def read_json(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def table(name):
    path = DATA / name
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check(label, actual, reference, abs_tol=2e-7, rel_tol=3e-9):
    require(math.isclose(actual, reference, abs_tol=abs_tol, rel_tol=rel_tol),
            f"{label}: computed {actual:.16g}, reference {reference:.16g}")
    return actual


def probability(label, actual, reference):
    return check(label, actual, reference, abs_tol=1e-300, rel_tol=3e-8)


def check_files():
    entries = {}
    for line in (DATA / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ", 1)
        require(name == Path(name).name and name not in entries, "Invalid data receipt")
        entries[name] = digest
    require(set(entries) == {p.name for p in DATA.iterdir() if p.name != "SHA256SUMS"},
            "Data file list differs from SHA256SUMS")
    for name, digest in entries.items():
        require(hashlib.sha256((DATA / name).read_bytes()).hexdigest() == digest,
                f"SHA-256 mismatch for {name}")


def dot(a, b):
    return math.fsum(x*y for x, y in zip(a, b, strict=True))


def submatrix(matrix, ids):
    return [[matrix[i][j] for j in ids] for i in ids]


def cholesky(matrix):
    lower = []
    for i, row in enumerate(matrix):
        v = []
        for j in range(i):
            v.append((row[j] - dot(v, lower[j][:j])) / lower[j][j])
        v.append(math.sqrt(row[i] - dot(v, v)))
        lower.append(v)
    return lower


def whiten(lower, values):
    out = []
    for row, y in zip(lower, values, strict=True):
        out.append((y - dot(row[:-1], out)) / row[-1])
    return out


def solve_cholesky(lower, rhs):
    result = whiten(lower, rhs)
    for i in reversed(range(len(result))):
        result[i] = (result[i] - math.fsum(lower[j][i]*result[j]
                     for j in range(i+1, len(result)))) / lower[i][i]
    return result


def ols(columns, y):
    normal = [[dot(a, b) for b in columns] for a in columns]
    lower = cholesky(normal)
    return solve_cholesky(lower, [dot(x, y) for x in columns]), lower


def chi_survival(chi2, dof):
    if chi2 == 0:
        return 1.0
    x = chi2 / 2
    shape = 0.5 if dof % 2 else 1.0
    terms = [math.erfc(math.sqrt(x)) if dof % 2 else math.exp(-x)]
    while shape < dof/2:
        terms.append(math.exp(-x + shape*math.log(x) - math.lgamma(shape+1)))
        shape += 1
    return min(1.0, math.fsum(terms))


def percentile(sorted_values, fraction):
    index = (len(sorted_values)-1) * fraction
    lo, hi = math.floor(index), math.ceil(index)
    return sorted_values[lo] + (index-lo) * (sorted_values[hi]-sorted_values[lo])


def wilson(hits, n):
    z = statistics.NormalDist().inv_cdf(0.975)
    mid = (hits + z*z/2) / (n + z*z)
    half = z*math.sqrt(hits*(n-hits)/n + z*z/4) / (n+z*z)
    return max(0.0, mid-half), min(1.0, mid+half)


def load_covariance(n):
    matrices = {key: [[0.0]*n for _ in range(n)] for key in ("depth", "mock", "odd_even")}
    for row in table("spectral_covariance.csv.gz"):
        i, j = int(row["row"]), int(row["col"])
        require(0 <= i < n and 0 <= j < n, "Covariance index outside the spectral table")
        for key, mat in matrices.items():
            mat[i][j] = float(row[key+"_ppm2"])
    return matrices


def noise_curve(residual, times, mask):
    """Non-overlapping time averages and adjacent-block Allan variance within each OOT run."""
    cadence = statistics.median(b-a for a,b in zip(times, times[1:]))
    sigma = statistics.stdev(v for v,keep in zip(residual,mask) if keep and math.isfinite(v))
    runs = []
    for i, (v, keep) in enumerate(zip(residual, mask)):
        if keep and math.isfinite(v):
            if i == 0 or not mask[i-1] or not math.isfinite(residual[i-1]) or times[i]-times[i-1] > 1.6*cadence:
                runs.append([])
            runs[-1].append(v)
    sizes = {1} | {max(2,round(m/(cadence*1440))) for m in (1,2,4,8,12,16,24)}
    result = []
    for k in sorted(sizes):
        blocks = [[statistics.fmean(run[i:i+k]) for i in range(0,len(run)-k+1,k)] for run in runs]
        means = [v for seg in blocks for v in seg]
        if len(means) < 4:
            continue
        white = sigma/math.sqrt(k)
        rms = statistics.stdev(means)
        adjacent = [(b-a)**2 for seg in blocks for a,b in zip(seg,seg[1:])]
        allan = statistics.fmean(adjacent)/2 if adjacent else None
        result.append(dict(n=k, minutes=k*cadence*1440, groups=len(means), rms_ppm=rms,
                           white_ppm=white, beta=rms/white, allan_variance_ppm2=allan))
    return max([1.0]+[r["beta"] for r in result]), result


def check_astrometry(astrometry):
    """Cross-check ESA's J2000 position by rectilinear propagation of the catalogued space motion."""
    g = astrometry["gaia_catalogue_row"]
    ra, dec = map(math.radians, (g["ra"], g["dec"]))
    cos, sin = math.cos, math.sin
    direction = (cos(ra)*cos(dec), sin(ra)*cos(dec), sin(dec))
    east, north = (-sin(ra),cos(ra),0), (-cos(ra)*sin(dec),-sin(ra)*sin(dec),cos(dec))
    mas_to_rad = math.radians(1/3_600_000)
    distance_km = 3.085677581491367e13 * 1000/g["parallax"]
    radial_rate = g["radial_velocity"] * 31_557_600 / distance_km
    dt = 2000.0 - g["ref_epoch"]
    x,y,z = [r + dt*(r*radial_rate + mas_to_rad*(a*g["pmra"]+b*g["pmdec"]))
             for r,a,b in zip(direction,east,north)]
    check("host J2000 RA",math.degrees(math.atan2(y,x))%360,astrometry["ra_j2000_deg"],1e-8,0)
    check("host J2000 Dec",math.degrees(math.atan2(z,math.hypot(x,y))),astrometry["dec_j2000_deg"],1e-8,0)


def describe_visits(summary, curves, manifest):
    planet = summary["planet"]
    planet_name = planet["pl_name"]
    print(f"\n{planet_name} | R_p {planet['pl_rade']:.2f} Earth radii | T_eq {planet['pl_eqt']:.0f} K")
    astrometry = manifest["astrometry"]
    check_astrometry(astrometry)
    print(f"Host ICRS J2000.0 from Gaia DR4 {astrometry['source_id']}: "
          f"{astrometry['ra_j2000_deg']}, {astrometry['dec_j2000_deg']} deg")
    visits = {v["association"].split("_")[0]: v for v in manifest["associations"]}
    require(len(visits) == summary["n_visits"] and manifest["target"] == planet_name, "Visit manifest mismatch")
    shortlist = {r["association"]:r for r in table("archive_shortlist.csv")}
    require(all(r["planet"] == planet_name for r in shortlist.values()), "Shortlist target mismatch")
    for r in shortlist.values():
        check("catalogue radius",float(r["radius_earth"]),planet["pl_rade"])
        check("catalogue equilibrium temperature",float(r["eqt_K"]),planet["pl_eqt"])
    grouped = defaultdict(list)
    for row in curves:
        require(row["target"] == planet_name, "White-light target mismatch")
        grouped[row["visit"],row["detector"]].append(row)
    require(set(grouped) == {(w["visit"],w["detector"]) for w in summary["white"]}, "White series differ")
    for w in summary["white"]:
        tag = w["visit"],w["detector"]
        obs = grouped[tag]
        v = visits[tag[0]]
        require(w["release"] == v["release"] == shortlist[v["association"]]["release"], "Release date mismatch")
        require([int(r["integration"]) for r in obs if r["used"] == "0"] == w["integration_ids_rejected"],
                "Integration mask differs")
        check("integrations",len(obs),w["n"])
        check("accepted",sum(r["used"]=="1" for r in obs),w["used"])
        keep = [r["used"] == r["oot"] == "1" for r in obs]
        check("accepted OOT",sum(keep),w["oot_n"])
        residual = [float(r["observed_ppm"])-float(r["fit_ppm"]) for r in obs]
        times = [float(r["bjd_tdb"]) for r in obs]
        beta, bins = noise_curve(residual,times,keep)
        check("white beta",beta,w["beta"])
        for a,b in zip(bins,w["allan"],strict=True):
            for key, value in b.items():
                check("time-averaging "+key,a[key],value)
        minute = (w["t0_bjd_tdb"]-w["predicted_bjd_tdb"])*1440
        check("O-C (min)",minute,w["oc_min"],abs_tol=5e-7)
        print(f"  {tag[0]} {w['mode']}/{tag[1]} | public {w['release']} | {w['used']}/{len(obs)} used | "
              f"white depth {w['white_depth_ppm']:.0f} +/- {w['white_depth_error_ppm']:.0f} ppm | beta {beta:.2f}")
        for channel in ("white","blue"):
            bump = w["spot_"+channel]
            if bump:
                p = min(1.0, bump["trials"]*math.erfc(bump["z_local"]/math.sqrt(2))/2)
                probability("bump trials correction",p,bump["p_bonferroni"])
                print(f"    {channel} bump {bump['duration_min']} min, local {bump['z_local']:.2f} sigma, corrected p={p:.3g}")


def direct_fits(summary):
    groups = defaultdict(list)
    for row in table("differential_light_curves.csv.gz"):
        groups[row["visit"], row["detector"], row["gas"]].append(row)
    white = {(w["visit"],w["detector"]):w for w in summary["white"]}
    print("\nSame-detector band minus interpolated continuum | direct time-series fits")
    for test in summary["sensitivity"]["local_continuum_time_fits"]:
        v, detector, gas, variant = (test[k] for k in ("visit","detector","gas","variant"))
        series = groups[v,detector,gas]
        w = white[v,detector]
        center = w["oc_min"]/1440
        times = [float(r["relative_day"]) for r in series]
        design, values, errors, kept, oot = [], [], [], [], []
        for r,t in zip(series,times):
            baseline = [float(val) for key,val in r.items() if key.startswith("baseline_") and val]
            if variant in ("linear","quadratic"):
                baseline = baseline[:2]
                if variant == "quadratic":
                    baseline.append(baseline[1]**2)
            inside = r["used"]=="1"
            outside = r["oot"]=="1"
            if variant == "15_min_settling":
                inside = inside and t > times[0]+15/1440
            elif variant in ("ingress_half","egress_half"):
                inside = inside and (outside or (t<=center if variant=="ingress_half" else t>=center))
            elif variant in ("odd","even"):
                inside = inside and int(r["integration"]) % 2 == int(variant=="odd")
            elif variant.endswith("_bump_masked"):
                spot = w["spot_"+variant.split("_")[0]]
                inside = inside and abs(t-spot["relative_day"]) > (spot["duration_min"]/2+5)/1440
            design.append([float(r["transit_response"]),*baseline])
            values.append(float(r["differential_ppm"]))
            errors.append(float(r["error_ppm"]))
            kept.append(inside)
            oot.append(outside)
        idx = [i for i,ok in enumerate(kept) if ok]
        x = [[v/errors[i] for v in design[i]] for i in idx]
        coef, normal = ols(list(zip(*x)), [values[i]/errors[i] for i in idx])
        residual = [y-dot(row,coef) for row,y in zip(design,values)]
        scale = max(1.0, math.sqrt(math.fsum((residual[i]/errors[i])**2 for i in idx)/(len(idx)-len(coef))))
        sub = idx if variant in ("odd","even") else range(len(times))
        beta, _ = noise_curve([residual[i] for i in sub], [times[i] for i in sub],
                              [kept[i] and oot[i] for i in sub])
        variance = solve_cholesky(normal,[1.0]+[0.0]*(len(coef)-1))[0]
        se = math.sqrt(variance)*scale*beta
        check("direct amplitude",coef[0],test["band_minus_local_continuum_ppm"])
        check("direct standard error",se,test["sigma_ppm"])
        z = check("direct sigma",coef[0]/se,test["z"])
        print(f"  {v} {detector} {gas:3} {variant:19} {coef[0]:+.0f} +/- {se:.0f} ppm, {z:.2f} sigma")


def projection(spec, cov, kernel, field):
    ids, weights = kernel["row_indices"],kernel["weights"]
    amp = dot(weights, [float(spec[i][field]) for i in ids])
    variance = dot(weights, [dot([cov[i][j] for j in ids], weights) for i in ids])
    return amp, math.sqrt(variance)


def trial_bits(inputs, name):
    payload = inputs["trial_masks"][name]
    bits = zlib.decompress(base64.b64decode(payload, validate=True))
    require(len(bits)*8 == inputs["trials"], "Truncated trial bitmap: "+name)
    return int.from_bytes(bits, byteorder="big")


def exceedances(inputs, name, observed):
    """Count a right tail exactly using the resolved samples in the threshold's histogram bin."""
    dist = inputs["empirical_null_distributions"][name]
    packed = zlib.decompress(base64.b64decode(dist["counts_u32le_zlib_base64"], validate=True))
    hist = [n for n, in struct.iter_unpack("<I",packed)]
    index = math.floor(observed*dist["bins_per_unit"])
    shell = dist["resolved_values"]
    require(sum(hist)==inputs["trials"] and index==dist["resolved_bin"], "Inconsistent null distribution: "+name)
    require(len(shell)==(hist[index] if index<len(hist) else 0), "Incomplete threshold bin: "+name)
    return sum(hist[index+1:])+sum(v>=observed for v in shell)


def band_controls(summary, spec, cov, inputs, blanks):
    n = inputs["trials"]
    print("\nLocalized NIRSpec template fits | parity and shifted OOT transits")
    refs = summary["sensitivity"]["NIRSpec_conditional_band_tests"]
    for i,(kernel,ref) in enumerate(zip(inputs["conditional"],refs,strict=True)):
        require(kernel["additional_shapes"]==ref["additional_shapes"] and kernel["gas"]==ref["gas"],"Kernel identity differs")
        vals = {}
        for field in ("depth_ppm","odd_ppm","even_ppm","mock_ppm"):
            vals[field],se = projection(spec,cov,kernel,field)
            check(field,vals[field],ref["amp_ppm" if field=="depth_ppm" else field])
        amp, mock = vals["depth_ppm"],vals["mock_ppm"]
        delta = check("odd minus even",vals["odd_ppm"]-vals["even_ppm"],ref["split_difference_ppm"])
        check("template error",se,ref["sigma_ppm"])
        z = check("template sigma",amp/se,ref["z"])
        ps = {}
        for tag, obs in (("mock",mock),("split",delta)):
            if i == 0:
                hits = sum(abs(v)>=abs(obs) for v in blanks["CH4_"+tag+"_ppm"])
            else:
                hits = exceedances(inputs,f"conditional/{i}/{tag}",abs(obs))
            ps[tag] = probability(tag+" p",(hits+1)/(n+1),ref[tag+"_two_sided_p"])
        blend = " + ".join(k.replace("\u2013", "-") for k in kernel["additional_shapes"]) or "local template"
        print(f"  {ref['gas']} {blend}: {amp:+.0f} +/- {se:.0f} ppm, {z:.2f} local sigma | "
              f"odd/even {vals['odd_ppm']:+.0f}/{vals['even_ppm']:+.0f} ppm, p={ps['split']:.3g} | "
              f"OOT mock {mock:+.1f} ppm, p={ps['mock']:.3g}")
    for ker,ref in zip(inputs["secondary"],summary["sensitivity"]["independent_CH4_secondary"],strict=True):
        amp,se = projection(spec,cov,ker,"depth_ppm")
        for k,v in (("amp_ppm",amp),("sigma_ppm",se),("z",amp/se)):
            check("SOSS secondary "+k,v,ref[k])
        print(f"  {ker['visit']} SOSS {ker['band'].replace(chr(181), 'u')} ({ker['nuisance']}): {amp:+.0f} +/- {se:.0f} ppm, {amp/se:.2f} local sigma")


def injections(summary, spec, cov, inputs, blanks):
    n = inputs["trials"]
    print("\nPre-specified bands | signed peaks, one-sided 95% upper bounds and injection recovery")
    for scope, gases in inputs["projections"].items():
        ref = summary if scope=="joint" else summary["visit_fits"][scope]
        blank_flags = {}
        for gas,ker in gases.items():
            amp,se = projection(spec,cov,ker,"depth_ppm")
            band = ref["bands"][gas+"_band"]
            check("peak",amp,band["amplitude_ppm"])
            check("peak error",se,band["sigma_ppm"])
            if scope == "joint":
                noise = blanks[gas+"_ppm"]
                tail = percentile(sorted(noise),0.05)
                limit = max(0.,amp)+max(1.644854*se,-tail)
                check("one-sided upper bound",limit,band["upper95_peak_ppm"])
                probability("one-sided null p",(1+sum(v>=amp for v in noise))/(n+1),band["null_p_one_sided"])
                print(f"  {scope} {gas}: {amp:+.0f} +/- {se:.0f} ppm | one-sided 95% upper limit {limit:.0f} ppm ({limit:.5f})")
            for row in [r for r in ref["injections"] if r["gas"]==gas]:
                a, threshold = row["injected_ppm"],row["threshold_z"]
                check("trial count",n,row["n"])
                if scope == "joint":
                    signal = ker["injection_response_ppm"][str(a)]
                    recovered = [v+signal for v in noise]
                    hits = sum(v/se>=threshold for v in recovered)
                    ordered = sorted(recovered)
                    check("recovery median",statistics.median(ordered),row["recovered_median_ppm"])
                    for frac,val in zip((.16,.84),row["recovered_p16_p84_ppm"]):
                        check("recovery percentile",percentile(ordered,frac),val)
                    if a==0:
                        blank_flags[gas] = [v/se>=threshold for v in recovered]
                else:
                    flags = trial_bits(inputs,f"{scope}/{gas}/{a}")
                    hits = flags.bit_count()
                    if a==0:
                        blank_flags[gas] = flags
                check("recoveries",hits,row["hits"])
                check("recovery fraction",hits/n,row["fraction"])
                for observed,expected in zip(wilson(hits,n),row["wilson95"]):
                    check("Wilson interval",observed,expected)
                print(f"    {scope} {gas} {a:3d} ppm injected: {hits:,}/{n:,} ({100*hits/n:.2f}%)")
        fp = (sum(x or y for x,y in zip(blank_flags["CH4"],blank_flags["CO2"],strict=True))
              if scope=="joint" else (blank_flags["CH4"] | blank_flags["CO2"]).bit_count())
        pair = ref["primary_pair_false_positive"]
        check("paired blanks",fp,pair["false_positives"])
        check("paired trials",n,pair["trials"])
        upper = check("Wilson upper rate",wilson(fp,n)[1],pair["wilson95"][1])
        print(f"  {scope} either-band blank false positives: {fp} / {n:,} | 95% Wilson upper rate {100*upper:.4f}%")
    print("  Independently refitted synthetic light curves")
    for r in summary["nonlinear_injections"]:
        amp = r["amplitudes_ppm"]
        se = summary["bands"][r["gas"]+"_band"]["sigma_ppm"]
        hits = sum(a/se>=3.5 for a in amp)
        check("nonlinear refit trials",len(amp),r["trials"])
        check("nonlinear refit hits",hits,r["hits"])
        check("nonlinear refit median",statistics.median(amp),r["median_recovered_ppm"])
        print(f"    {r['gas']} {r['injected_ppm']:3d} ppm: {hits}/{len(amp)} | median {statistics.median(amp):+.1f} ppm")


def repeatability(summary, spec, cov):
    print("\nRepeat transits | common spectrum with a free grey offset")
    total = dof = 0
    for instrument,ref in summary["consistency_by_instrument"].items():
        groups = defaultdict(dict)
        for i,r in enumerate(spec):
            if (r["detector"]=="SOSS") == (instrument=="SOSS"):
                groups[r["visit"]][r["wavelength_um"]]=i
        waves = sorted(set.intersection(*(set(g) for g in groups.values()))) if len(groups)>1 else []
        check("overlapping bins",len(waves),ref["overlapping_bins"])
        if not waves:
            require(ref["p"] is None and ref["dof"]==0,"Unexpected repeat measurement")
            print(f"  {instrument}: no overlapping bins in independent visits")
            continue
        a,b = groups.values()
        pairs = [(a[w],b[w]) for w in waves]
        d = [float(spec[i]["depth_ppm"])-float(spec[j]["depth_ppm"]) for i,j in pairs]
        dc = [[cov[i][k]+cov[j][l]-cov[i][l]-cov[j][k] for k,l in pairs] for i,j in pairs]
        lower = cholesky(dc)
        y,x = whiten(lower,d),whiten(lower,[1.0]*len(d))
        offset = dot(x,y)/dot(x,x)
        chi = math.fsum((b-offset*a)**2 for a,b in zip(x,y))
        df = len(d)-1
        check("repeat chi-square",chi,ref["chi2"])
        check("repeat dof",df,ref["dof"])
        p = probability("repeat p",chi_survival(chi,df),ref["p"])
        print(f"  {instrument}: chi2 = {chi:.1f} / {df}, p = {p:.3g}")
        total += chi
        dof += df
    check("all repeat chi-square",total,summary["consistency"]["chi2"])
    check("all repeat dof",dof,summary["consistency"]["dof"])
    if dof:
        p = probability("all repeat p",chi_survival(total,dof),summary["consistency"]["p"])
        print(f"  Combined: chi2 = {total:.1f} / {dof}, p = {p:.3g}")


def model_and_null_tests(summary, spec, cov, inputs):
    visits = sorted({r["visit"] for r in spec})
    joint = list(range(len(spec)))
    scopes = [("joint",joint,summary)]
    for v in visits:
        scopes.append((v,[i for i in joint if spec[i]["visit"]==v],summary["visit_fits"][v]))
        scopes.append(("omit "+v,[i for i in joint if spec[i]["visit"]!=v],summary["leave_one_visit_out"][v]))
    for key,models in summary["sensitivity"]["passband_refits"].items():
        ids = []
        for i,r in enumerate(spec):
            soss = r["detector"]=="SOSS"
            w = float(r["wavelength_um"])
            if {"exclude_last_SOSS_bin":not soss or w<2.7,"exclude_SOSS_overlap_above_2p4":not soss or w<2.4,
                "SOSS_only_below_2p4":soss and w<2.4,"NIRSpec_only":not soss}[key]:
                ids.append(i)
        scopes.append((key,ids,{"models":models}))
    print("\nAtmosphere fits | BIC = chi2 + k ln(n) | differences relative to flat H0 and stellar H1")
    for scope,ids,entry in scopes:
        models = entry["models"]
        groups = [(spec[i]["visit"],spec[i]["detector"]) for i in ids]
        y = [float(spec[i]["depth_ppm"]) for i in ids]
        lower = cholesky(submatrix(cov["depth"],ids))
        bic = {}
        for h,m in models.items():
            fit = [float(spec[i][h+"_ppm"]) for i in ids] if scope=="joint" else m["fit_ppm"]
            k = len(set(groups))+len(m["parameters"])+int(bool(m["gases"]))
            check("model n",len(y),m["n"])
            check("model k",k,m["k"])
            check("model dof",len(y)-k,m["dof"])
            residual = whiten(lower,[a-b for a,b in zip(y,fit,strict=True)])
            chi = check("model chi2",dot(residual,residual),m["chi2"])
            if m["dof"] > 0:
                probability("model goodness of fit",chi_survival(chi,m["dof"]),m["p_gof"])
            if m["aicc"] is not None:
                check("model AICc",chi+2*k+2*k*(k+1)/(len(y)-k-1),m["aicc"])
            bic[h] = check("model BIC",chi+k*math.log(len(y)),m["bic"])
        for h,m in models.items():
            d0 = check("BIC vs flat",bic[h]-bic["H0"],m["delta_bic_vs_flat"])
            d1 = check("BIC vs TLSE",bic[h]-bic["H1"],m["delta_bic_vs_tlse"])
            print(f"  {scope:30} {h}  BIC {bic[h]:9.3f}  dH0 {d0:+8.2f}  dH1 {d1:+8.2f}  chi2/dof {m['chi2']:.1f}/{m['dof']}")
        if "model_bootstrap" in entry:
            bs = entry["model_bootstrap"]
            require(sum(bs["bic_wins"].values())==bs["trials"], "Incomplete model refit outcome table")
            wins = ", ".join(f"{h} {k}" for h,k in bs["bic_wins"].items())
            print(f"    archived BIC selections over {bs['trials']} nonlinear perturbation refits: {wins}")
        for tag,ref in entry.get("nulls",{}).items():
            mock = tag=="oot_mock"
            vector = [float(spec[i]["mock_ppm"]) if mock else float(spec[i]["odd_ppm"])-float(spec[i]["even_ppm"]) for i in ids]
            lower = cholesky(submatrix(cov["mock" if mock else "odd_even"],ids))
            white = whiten(lower,vector)
            columns = [whiten(lower,[float(g==k) for g in groups]) for k in sorted(set(groups))]
            coef,_ = ols(columns,white)
            residual = [y-dot(row,coef) for y,row in zip(white,zip(*columns))]
            chi = check("control shape chi2",dot(residual,residual),ref["shape_chi2"])
            df = int(check("control shape dof",len(ids)-len(coef),ref["shape_dof"]))
            p = probability("analytic shape p",chi_survival(chi,df),ref["shape_p"])
            absolute = check("control zero chi2",dot(white,white),ref["zero_chi2"])
            probability("control zero p",chi_survival(absolute,len(ids)),ref["zero_p"])
            n = inputs["trials"]
            emp = probability("empirical shape p",(1+exceedances(inputs,scope+"/"+tag,chi))/(n+1),ref["empirical_shape_p"])
            print(f"    {tag}: shape chi2/dof {chi:.1f}/{df}, analytic p={p:.3g}, empirical p={emp:.3g}")


def main():
    check_files()
    summary_path, = DATA.glob("*_summary.json")
    s = read_json(summary_path.name)
    manifest = read_json("mast_manifest.json")
    inputs = read_json("control_inputs.json")
    spec = table("transmission_spectra.csv")
    require(len(spec)==s["n_spectral_measurements"] and all(r["target"]==s["planet"]["pl_name"] for r in spec),
            "Spectral table and target summary differ")
    cov = load_covariance(len(spec))
    for i,r in enumerate(spec):
        check("spectral index and variance",math.sqrt(cov["depth"][i][i]),float(r["covariance_sigma_ppm"]))
    blanks = defaultdict(list)
    for row in table("blank_projections.csv.gz"):
        for key,val in row.items():
            blanks[key].append(float(val))
    require(all(len(arr)==inputs["trials"] for arr in blanks.values()),"Blank trial count mismatch")
    require(inputs["trials"]==manifest["mission_reproducibility"]["held_out_draws"],"Reference trial count differs")
    describe_visits(s,table("white_light.csv"),manifest)
    direct_fits(s)
    band_controls(s,spec,cov["depth"],inputs,blanks)
    repeatability(s,spec,cov["depth"])
    injections(s,spec,cov["depth"],inputs,blanks)
    model_and_null_tests(s,spec,cov,inputs)
    require(s["discovery_tests"]["passes"] is False and s["simultaneous_CH4_CO2_gate"] is False,
            "The P2 release interpretation disagrees with the source gates")
    print("\nPASS | all data receipts and numeric comparisons verified offline")


if __name__ == "__main__":
    try:
        main()
    except (OSError,ValueError,KeyError,ArithmeticError) as exc:
        sys.exit(f"FAIL | {exc}")
