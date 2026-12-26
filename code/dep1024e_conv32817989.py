#!/usr/bin/env python3
"""Convert the ten figure files from the pinned release.
figshare 32817989 (doi:10.26180/32817989.v1, CC BY 4.0; Shimaoka, Hemmi, Leung, Price, Banks, Nourski, Tsuchiya; registered
report "Common signatures of loss of responsiveness in human and macaque electrocorticogram") -> BIDS iEEG of the HUMAN
single-channel ECoG epochs held in the release's MATLAB tables (TimeSeries_all / data_barcode.TimeSeries, columns Name/Data).
Macaque rows are not converted. Every human epoch key (subject, channel, epoch, state) is collected from every table of every
release MAT; equal keys must carry bit-identical data (else abort). One run per source session; epochs written back to back
(BrainVision IEEE_FLOAT_32 with a float32 read-back check).
Sampling rate: NOT stored in the release. 1000 Hz from the Stage 2 manuscript (PsyArXiv doi:10.31234/osf.io/7gync_v2): "our main
Registered Report analysis used brief 200-ms intracranial ECoG epochs sampled at 1 kHz"; human data "down sampled to 1000 Hz";
consistent with 201 samples per 200-ms epoch. Units: not stated anywhere -> n/a.
Usage: dep1024e_conv32817989.py <release files dir> <out bids dir>"""
import os, sys, json, glob, hashlib, collections, shutil
import numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
from matio import load_from_mat
import pandas as pd

SRC, T = sys.argv[1:3]
if os.path.exists(T):
    sys.exit(f"dest exists: {T}")
FS = 1000.0
STATE_ORDER = {"awake": 0, "sedated": 1, "unconscious": 2}

def walk(o, path, found):
    if isinstance(o, pd.DataFrame):
        if "Data" in o.columns and "Name" in o.columns: found.append((path, o))
        return
    if isinstance(o, dict):
        for k, v in o.items(): walk(v, f"{path}.{k}", found)
    elif isinstance(o, np.ndarray) and o.dtype == object:
        for i, v in enumerate(o.ravel()[:50]): walk(v, f"{path}[{i}]", found)
    elif hasattr(o, "__dict__") and not isinstance(o, (str, bytes)):
        for k, v in vars(o).items(): walk(v, f"{path}.{k}", found)

def sname(x):
    return x if isinstance(x, str) else str(np.asarray(x).ravel()[0])

def parse(s):
    return dict(kv.split(":", 1) for kv in s.split(",") if ":" in kv)

# ---- source checksums (figshare md5 already verified by the INSPECT-104 fetch; record sha256 of the files read)
src_files = sorted(glob.glob(SRC + "/*.mat"))
srcsha = {}
for f in src_files:
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
    srcsha[os.path.basename(f)] = h.hexdigest()

expected = json.loads((ROOT / "code/conversion_report.json").read_text())["source_sha256"]
if srcsha != expected:
    sys.exit("Provide exactly the ten figure MAT files matching the conversion report")
ep = {}          # key -> (data float64, name string, source)
nsrc = collections.Counter(); macaque = collections.Counter()
for f in src_files:
    b = os.path.basename(f)
    d = load_from_mat(f)
    found = []
    for k, v in d.items():
        if not k.startswith("__"): walk(v, k, found)
    for path, t in found:
        for nm, x in zip(t["Name"], t["Data"]):
            s = sname(nm); nd = parse(s)
            subj = nd.get("subject", "")
            if not subj[:3].isdigit():
                macaque["macaque_rows_all_tables"] += 1; continue   # session names carry dates: count only
            a = np.asarray(x, dtype=np.float64).ravel().copy()
            key = (subj, nd["channel"], int(nd["epoch"]), nd["state"])
            if key in ep:
                if not (ep[key][0].shape == a.shape and np.array_equal(ep[key][0], a) and ep[key][1] == s):
                    sys.exit(f"CONFLICT {key} {ep[key][2]} vs {b}:{path}")
                continue
            ep[key] = (a, s, f"{b}:{path}"); nsrc[f"{b}:{path}"] += 1
    del d
print("human epochs", len(ep), "first source per table", dict(nsrc), "macaque rows skipped", dict(macaque), flush=True)

# ---- group into runs
runs = collections.defaultdict(list)
for key in ep: runs[(key[0], key[1])].append(key)
def subses(subj):
    if "_" in subj:
        s, y, _ = subj.split("_", 2); return s, y
    return subj, "pilot"
os.makedirs(T)
W = lambda p, txt: (os.makedirs(os.path.dirname(p), exist_ok=True), open(p, "w", encoding="utf-8").write(txt))
part = {}; report = {"runs": [], "source_sha256": srcsha, "macaque_rows_skipped": dict(macaque)}
rt_all = True; tot_s = 0.0
for (subj, ch), keys in sorted(runs.items()):
    keys.sort(key=lambda k: (STATE_ORDER[k[3]], k[2]))
    lens = {ep[k][0].size for k in keys}
    if len(lens) != 1: sys.exit(f"mixed epoch lengths {subj} {lens}")
    L = lens.pop()
    s, ses = subses(subj)
    nd0 = parse(ep[keys[0]][1])
    if s in part and (part[s]["age"], part[s]["sex"]) != (nd0.get("age"), nd0.get("sex")):
        sys.exit(f"participant mismatch {s}")
    part[s] = dict(age=nd0.get("age") or "n/a", sex=nd0.get("sex") or "n/a")
    base = f"sub-{s}/ses-{ses}/ieeg/sub-{s}_ses-{ses}_task-propofol"
    X = np.stack([ep[k][0] for k in keys])            # epochs x samples, float64
    x32 = X.astype("<f4").ravel()
    os.makedirs(os.path.dirname(f"{T}/{base}"), exist_ok=True)
    x32.tofile(f"{T}/{base}_ieeg.eeg")
    chname = f"ch{ch}"
    W(f"{T}/{base}_ieeg.vhdr", f"""Brain Vision Data Exchange Header File Version 1.0
; Written by harness/dep1024e_conv32817989.py from figshare 32817989 (epochs written back to back)

[Common Infos]
Codepage=UTF-8
DataFile=sub-{s}_ses-{ses}_task-propofol_ieeg.eeg
MarkerFile=sub-{s}_ses-{ses}_task-propofol_ieeg.vmrk
DataFormat=BINARY
DataOrientation=MULTIPLEXED
NumberOfChannels=1
SamplingInterval=1000

[Binary Infos]
BinaryFormat=IEEE_FLOAT_32

[Channel Infos]
Ch1={chname},,1,n/a
""")
    mk = ["Brain Vision Data Exchange Marker File, Version 1.0", "", "[Common Infos]", "Codepage=UTF-8",
          f"DataFile=sub-{s}_ses-{ses}_task-propofol_ieeg.eeg", "", "[Marker Infos]"]
    ev = ["onset\tduration\tsample\ttrial_type\tpropofol_dose\tsource_epoch"]
    for i, k in enumerate(keys):
        nd = parse(ep[k][1])
        mk.append(f"Mk{i+1}=New Segment,,{i*L+1},1,0")
        ev.append(f"{i*L/FS:.3f}\t{L/FS:.3f}\t{i*L}\t{k[3]}\t{nd.get('dose','n/a')}\t{k[2]}")
    W(f"{T}/{base}_ieeg.vmrk", "\n".join(mk) + "\n")
    W(f"{T}/{base}_events.tsv", "\n".join(ev) + "\n")
    W(f"{T}/{base}_channels.tsv", "name\ttype\tunits\tlow_cutoff\thigh_cutoff\tsampling_frequency\tstatus\tdescription\n"
      f"{chname}\tECOG\tn/a\tn/a\tn/a\t1000\tgood\tsingle frontal subdural ECoG contact (source channel index {ch}); "
      "sampling rate 1000 Hz from the Stage 2 "
      "manuscript (not stored in the release); unit not stated by the source\n")
    # electrodes: the release gives no coordinates (only the lobe label "frontal"); required by BIDS for iEEG -> n/a coordinates
    eb = f"{T}/sub-{s}/ses-{ses}/ieeg/sub-{s}_ses-{ses}_space-Other"
    W(eb + "_electrodes.tsv", "name\tx\ty\tz\tsize\tgroup\n" + f"{chname}\tn/a\tn/a\tn/a\tn/a\tfrontal\n")
    W(eb + "_coordsystem.json", json.dumps({"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
        "iEEGCoordinateSystemDescription": "No electrode coordinates in the release; the release labels the contact's lobe as frontal (column group)."}, indent=2) + "\n")
    dur = X.shape[0] * L / FS; tot_s += dur
    # Use the curated protocol metadata for this exact release.
    js = json.loads((ROOT / (base + "_ieeg.json")).read_text())
    if js["RecordingDuration"] != dur or js["SamplingFrequency"] != FS:
        sys.exit("Run timing differs from release metadata")
    W(f"{T}/{base}_ieeg.json", json.dumps(js, indent=2) + "\n")
    # read-back
    back = np.fromfile(f"{T}/{base}_ieeg.eeg", dtype="<f4").reshape(X.shape).astype(np.float64)
    rel = float(np.max(np.abs(back - X) / np.maximum(np.abs(X), 1e-12)))
    ok = np.array_equal(back, X.astype("<f4").astype(np.float64)) and rel < 1e-6
    rt_all &= ok
    st = collections.Counter(k[3] for k in keys)
    aw = X[[i for i, k in enumerate(keys) if k[3] == "awake"]]
    report["runs"].append(dict(file=base, channel=ch, epochs=X.shape[0], samples=L, states=dict(st),
                               seconds=dur, float32_max_rel_err=rel, readback_ok=ok,
                               awake_median_epoch_sd=float(np.median(aw.std(axis=1))) if len(aw) else None, absmax=float(np.abs(X).max())))
    print("RUN", base, X.shape, dict(st), f"rel={rel:.2e}", "ok" if ok else "BAD", flush=True)

W(f"{T}/participants.tsv", "participant_id\tspecies\tage\tsex\n" + "".join(f"sub-{s}\thomo sapiens\t{v['age']}\t{v['sex']}\n" for s, v in sorted(part.items())))
for name in ("participants.json", "task-propofol_events.json", "task-propofol_channels.json",
             "space-Other_electrodes.json", "dataset_description.json",
             "README.md", "CHANGES", "LICENSE", ".gitattributes"):
    shutil.copy2(ROOT / name, Path(T) / name)
hours = tot_s / 3600
os.makedirs(f"{T}/code", exist_ok=True)
shutil.copy2(os.path.abspath(__file__), f"{T}/code/dep1024e_conv32817989.py")
report.update(roundtrip_all_ok=bool(rt_all), hours=hours, n_subjects=len(part), n_runs=len(runs), n_epochs=len(ep), sampling_frequency=FS,
              sampling_frequency_source="Stage 2 manuscript doi:10.31234/osf.io/7gync_v2 (not stored in the release)")
W(f"{T}/code/conversion_report.json", json.dumps(report, indent=1) + "\n")
print(f"CONV_SUMMARY epochs={len(ep)} runs={len(runs)} subjects={len(part)} hours={hours:.4f} rt_all={rt_all}")
if not rt_all: sys.exit(1)
print("CONV_OK")
