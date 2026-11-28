import json
D="/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_methods/"
v=json.load(open(D+"pathb_methods_details.json"))
print("gate passes:", [k for k,d in v["verdict"].items() if d["gate_pass"]])
print("program passes:", [k for k,d in v["verdict"].items() if d["program_pass"]])
print("lam match:", v["provenance"]["lam_matches_recorded"], "mne:", v["provenance"]["mne_version"], "pipeline md5:", v["provenance"]["pipeline_py_md5"])
D1="/home/reza/zfs-1tb/connectome-neurotycho/monkey_bust/step1_threshold/"
v1=json.load(open(D1+"pathb_threshold_sweep_details.json"))
print("1A verdict:", json.dumps(v1["verdict"], indent=1)[:1500])
