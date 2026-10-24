#!/usr/bin/env python3
"""dep1024e converter (lane fig328-470units-1024; Bruno 25 Oct 01:06 CEST "you can upload as private, convert and etc...").
figshare 32817989 (doi:10.26180/32817989.v1, CC BY 4.0; Shimaoka, Hemmi, Leung, Price, Banks, Nourski, Tsuchiya; registered
report "Common signatures of loss of responsiveness in human and macaque electrocorticogram") -> BIDS iEEG of the HUMAN
single-channel ECoG epochs held in the release's MATLAB tables (TimeSeries_all / data_barcode.TimeSeries, columns Name/Data).
Macaque rows are not converted. Every human epoch key (subject, channel, epoch, state) is collected from every table of every
release MAT; equal keys must carry bit-identical data (else abort). One run per source session; epochs written back to back
(BrainVision IEEE_FLOAT_32), exact float64 values in sourcedata/ (.npy) because float32 is not exact for these values.
Sampling rate: NOT stored in the release. 1000 Hz from the Stage 2 manuscript (PsyArXiv doi:10.31234/osf.io/7gync_v2): "our main
Registered Report analysis used brief 200-ms intracranial ECoG epochs sampled at 1 kHz"; human data "down sampled to 1000 Hz";
consistent with 201 samples per 200-ms epoch. Units: not stated anywhere -> n/a.
Usage: dep1024e_conv32817989.py <release files dir> <out bids dir>"""
import os, sys, json, glob, hashlib, collections, shutil
import numpy as np
R = "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261001"
sys.path.insert(0, R + "/pylib_matio")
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
      "per-epoch mean removed and line noise removed (Chronux rmlinesc) by the authors; sampling rate 1000 Hz from the Stage 2 "
      "manuscript (not stored in the release); unit not stated by the source\n")
    # electrodes: the release gives no coordinates (only the lobe label "frontal"); required by BIDS for iEEG -> n/a coordinates
    eb = f"{T}/sub-{s}/ses-{ses}/ieeg/sub-{s}_ses-{ses}_space-Other"
    W(eb + "_electrodes.tsv", "name\tx\ty\tz\tsize\tgroup\n" + f"{chname}\tn/a\tn/a\tn/a\tn/a\tfrontal\n")
    W(eb + "_coordsystem.json", json.dumps({"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
        "iEEGCoordinateSystemDescription": "No electrode coordinates in the release; the release labels the contact's lobe as frontal (column group)."}, indent=2) + "\n")
    dur = X.shape[0] * L / FS; tot_s += dur
    js = {"TaskName": "propofol",
          "TaskDescription": "Propofol sedation/anaesthesia in the operating room (Univ. of Iowa); the release labels each epoch awake, "
                             "sedated or unconscious (OAA/S-based states of the paper).",
          "SamplingFrequency": FS,
          "SamplingFrequencyNote": "Not stored in figshare 32817989. 1000 Hz is taken from the Stage 2 manuscript "
                                   "(doi:10.31234/osf.io/7gync_v2: '200-ms intracranial ECoG epochs sampled at 1 kHz'; human ECoG "
                                   "'down sampled to 1000 Hz'); consistent with 201 samples per 200-ms epoch.",
          "PowerLineFrequency": 60, "RecordingType": "epoched", "EpochLength": L / FS, "RecordingDuration": dur,
          "ECOGChannelCount": 1, "SEEGChannelCount": 0, "EEGChannelCount": 0, "EOGChannelCount": 0, "ECGChannelCount": 0,
          "EMGChannelCount": 0, "MiscChannelCount": 0, "TriggerChannelCount": 0,
          "iEEGReference": "not stated in the release",
          "SoftwareFilters": {"MeanSubtraction": {"Description": "mean voltage subtracted from each epoch (authors)"},
                              "LineNoiseRemoval": {"Description": "Chronux rmlinesc per epoch, 9 tapers, time-bandwidth 5, pad 2 (authors)"},
                              "Downsampling": {"Description": "recorded at 2034.5 Hz (TDT RZ2) and down-sampled to 1000 Hz (paper)"}},
          "HardwareFilters": {"BandPass": {"Description": "0.7-800 Hz, 12 dB/octave, as the paper states for the auditory-stimulation sessions"}},
          "Manufacturer": "Tucker-Davis Technologies", "ManufacturersModelName": "RZ2",
          "ElectricalStimulation": False}
    W(f"{T}/{base}_ieeg.json", json.dumps(js, indent=2) + "\n")
    # exact float64 values + source labels
    sd = f"{T}/sourcedata/figshare-32817989/{os.path.basename(base)}"
    os.makedirs(os.path.dirname(sd), exist_ok=True)
    np.save(sd + "_epochs-float64.npy", X)
    W(sd + "_labels.tsv", "row\tsource_name\tfirst_source_table\n" + "".join(f"{i}\t{ep[k][1]}\t{ep[k][2]}\n" for i, k in enumerate(keys)))
    # read-back
    back = np.fromfile(f"{T}/{base}_ieeg.eeg", dtype="<f4").reshape(X.shape).astype(np.float64)
    rel = float(np.max(np.abs(back - X) / np.maximum(np.abs(X), 1e-12)))
    ok64 = np.array_equal(np.load(sd + "_epochs-float64.npy"), X)
    ok = ok64 and np.array_equal(back, X.astype("<f4").astype(np.float64)) and rel < 1e-6
    rt_all &= ok
    st = collections.Counter(k[3] for k in keys)
    aw = X[[i for i, k in enumerate(keys) if k[3] == "awake"]]
    report["runs"].append(dict(file=base, source_subject=subj, channel=ch, epochs=X.shape[0], samples=L, states=dict(st),
                               seconds=dur, float32_max_rel_err=rel, float64_exact=ok64, readback_ok=ok,
                               awake_median_epoch_sd=float(np.median(aw.std(axis=1))) if len(aw) else None, absmax=float(np.abs(X).max())))
    print("RUN", base, X.shape, dict(st), f"rel={rel:.2e}", "ok" if ok else "BAD", flush=True)

W(f"{T}/participants.tsv", "participant_id\tspecies\tage\tsex\n" + "".join(f"sub-{s}\thomo sapiens\t{v['age']}\t{v['sex']}\n" for s, v in sorted(part.items())))
W(f"{T}/participants.json", json.dumps({"species": {"Description": "species"}, "age": {"Description": "age as labelled in the release", "Units": "year"},
                                        "sex": {"Description": "sex as labelled in the release", "Levels": {"male": "male", "female": "female"}}}, indent=2) + "\n")
W(f"{T}/task-propofol_events.json", json.dumps({
    "trial_type": {"Description": "arousal state label of the epoch in the release", "Levels": {"awake": "awake (OAA/S 5)", "sedated": "sedated (responds to loud/repeated commands)", "unconscious": "unresponsive"}},
    "propofol_dose": {"Description": "value of the 'dose' field in the release label; the paper reports propofol infusion rates in microgram/kg/min (not restated in the release)"},
    "source_epoch": {"Description": "epoch number within its state in the release label"},
    "sample": {"Description": "first sample of the epoch in the concatenated run"}}, indent=2) + "\n")
W(f"{T}/dataset_description.json", json.dumps({
    "Name": "Human single-channel frontal ECoG epochs across propofol-induced loss of responsiveness (figshare 32817989, Shimaoka et al. registered report)",
    "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "CC-BY-4.0",
    "Authors": ["Daisuke Shimaoka", "Chikayo Hemmi", "Angus Leung", "Nicholas Seow Chiang Price", "Matthew I. Banks", "Kirill V. Nourski", "Naotsugu Tsuchiya"],
    "HowToAcknowledge": "Cite Shimaoka D, Hemmi C, Leung A, Price N, Banks MI, Nourski KV, Tsuchiya N. Registered report: Common signatures of loss of responsiveness in human and macaque electrocorticogram (Stage 2, PsyArXiv doi:10.31234/osf.io/7gync_v2) and the figshare record doi:10.26180/32817989.v1.",
    "EthicsApprovals": ["University of Iowa Institutional Review Board and the National Institutes of Health (as stated in the Stage 2 manuscript; protocol number not stated)"],
    "ReferencesAndLinks": ["https://doi.org/10.26180/32817989.v1", "https://doi.org/10.31234/osf.io/7gync_v2", "https://github.com/Chikayo-SH/xspecies-hctsa-stage2-public", "https://osf.io/zfwra/"],
    "SourceDatasets": [{"DOI": "doi:10.26180/32817989.v1", "URL": "https://doi.org/10.26180/32817989.v1"}],
    "GeneratedBy": [{"Name": "dep1024e_conv32817989.py", "Description": "harness/dep1024e_conv32817989.py (fig328-470units-1024 lane, October 2026): human epochs from the release MATLAB tables, BrainVision float32 + exact float64 in sourcedata"}]},
    indent=2, ensure_ascii=False) + "\n")
sub_list = ", ".join(f"sub-{s}" for s in sorted(part))
hours = tot_s / 3600
W(f"{T}/README", f"""# Human frontal ECoG epochs across propofol-induced loss of responsiveness (figshare 32817989)

Source: figshare record 32817989 (Monash Bridges, doi:10.26180/32817989.v1, CC BY 4.0), "data used to reproduce the figures
presented in the Stage 2 manuscript of the registered report entitled 'Common Signatures of Loss of Responsiveness in Human and
Macaque Electrocorticogram'" (Shimaoka, Hemmi, Leung, Price, Banks, Nourski, Tsuchiya; Stage 2 preprint
doi:10.31234/osf.io/7gync_v2).

## What is here
The release holds figure-level hctsa results and, inside MATLAB tables (`TimeSeries_all` in data_figure2A/2CD/6 and
data_supplementary_figure3, `data_barcode(2).TimeSeries` in data_figure5), the time series the authors fed to hctsa. This
dataset contains only the HUMAN epochs: one frontal subdural ECoG contact per session, 200-ms epochs of 201 samples, labelled
awake / sedated / unconscious under propofol (University of Iowa neurosurgical patients). {len(ep)} epochs, {len(runs)} runs,
{len(part)} people ({sub_list}), {hours:.4f} h of epochs (not continuous). Every human epoch that occurs in several MAT files was
checked to be bit-identical across them; each is written once. Macaque epochs (Macaca fuscata) are not included.

- One run per source session: `ses-2018` / `ses-2020` are the release's session names "<patient>_2018_anesthesia" and
  "<patient>_2020_anesthesia" (year only). `ses-pilot` is the human set labelled "376" in data_figure2A/2CD (the Stage 1 pilot
  human, 346 awake + 346 unconscious epochs, contact 134). The paper describes the pilot participant as a 30-year-old male, while
  the release labels of these epochs say female, 48 (the same as patient 376's other sessions); kept as released.
- Epochs are written back to back (BrainVision float32, `RecordingType` epoched); each epoch starts with a `New Segment` marker
  and an `events.tsv` row (state, the release's dose label, epoch number). They are not contiguous in time; their order within a
  state is the release's epoch numbering, not necessarily recording order.
- `sourcedata/figshare-32817989/`: the exact float64 values of every run (`*_epochs-float64.npy`, epochs x samples; float32 is not
  exact for these values, max relative error < 1e-6) and the release label string of each epoch (`*_labels.tsv`).
- The authors' preprocessing (paper): mean subtracted per epoch; line noise removed per epoch with Chronux rmlinesc (9 tapers, TW 5,
  pad 2); human ECoG recorded with a TDT RZ2 at 2034.5 Hz, down-sampled to 1000 Hz and denoised (Kovach & Gander 2016). The full
  recordings are not in the release ("available upon request ... University of Iowa Division of Sponsored Projects").

## Sampling rate (NOT stated in the release)
The release stores no sampling rate. `SamplingFrequency` = 1000 Hz is taken from the Stage 2 manuscript
(doi:10.31234/osf.io/7gync_v2): "our main Registered Report analysis used brief 200-ms intracranial ECoG epochs sampled at 1 kHz",
and for the human data "The recorded ECoG data were down sampled to 1000 Hz". 201 samples per 200-ms epoch agree with 1000 Hz.
The analysis code (github.com/Chikayo-SH/xspecies-hctsa-stage2-public) states no rate. Treat 1000 Hz as derived from the paper,
not from the data files.

## Units (NOT stated)
Neither the release nor the paper states the unit of the values; `units` = n/a. Per-run magnitudes are in
code/conversion_report.json (median SD of awake epochs, absolute maximum). Values are written unchanged.

## Ethics (quoted from the Stage 2 manuscript)
"Research protocols involving human ECoG recording were approved by the University of Iowa Institutional Review Board and the
National Institutes of Health, and written informed consent was obtained from all subjects."

## Privacy
Subjects are the release's numeric patient codes; ages and sex as labelled in the release. No names or dates besides the session
year. The release MAT files themselves are not copied (they also hold macaque session names and figure data).
""")
W(f"{T}/CHANGES", "1.0.0 2026-10-01\n  - Private NEMAR copy: human ECoG epochs of figshare 32817989 converted to BIDS (dep1024e).\n")
os.makedirs(f"{T}/code", exist_ok=True)
shutil.copy2(os.path.abspath(__file__), f"{T}/code/dep1024e_conv32817989.py")
report.update(roundtrip_all_ok=bool(rt_all), hours=hours, n_subjects=len(part), n_runs=len(runs), n_epochs=len(ep), sampling_frequency=FS,
              sampling_frequency_source="Stage 2 manuscript doi:10.31234/osf.io/7gync_v2 (not stored in the release)")
W(f"{T}/code/conversion_report.json", json.dumps(report, indent=1) + "\n")
print(f"CONV_SUMMARY epochs={len(ep)} runs={len(runs)} subjects={len(part)} hours={hours:.4f} rt_all={rt_all}")
if not rt_all: sys.exit(1)
print("CONV_OK")
