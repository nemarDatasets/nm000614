# Absolute paths in `code/` (close-out, 3 Nov 2026)

The conversion scripts were run on Voyager (SDSC) inside Kubernetes Jobs and keep the paths of that environment. They are listed here instead of being edited, so the scripts stay exactly as run. To re-run a script, replace each path with the location named in the last column.

| file | line | path as written | what it is / what to use |
|---|---|---|---|
| `code/dep1024e_conv32817989.py` | 15 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261001` | earlier campaign root on Voyager (no longer exists); read it as your working directory |
| `code/dep1024e_conv32817989.py` | 104 | `harness/dep1024e_conv32817989.py` | shipped here as `code/dep1024e_conv32817989.py` |
