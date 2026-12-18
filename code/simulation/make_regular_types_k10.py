import subprocess, networkx as nx, csv, os
from networkx.algorithms.isomorphism import GraphMatcher
os.makedirs("data/graph_catalog_k10", exist_ok=True); os.chdir("data/graph_catalog_k10")
n = 10
with open("regular_types_k10.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["d", "m", "Type", "VT", "Aut", "Edges"])
    for d in range(2, 10):
        for i, s in enumerate(subprocess.run(["geng", "-cq", f"-d{d}", f"-D{d}", str(n)],
                                             capture_output=True, text=True).stdout.split()):
            G = nx.from_graph6_bytes(s.encode()); A = list(GraphMatcher(G, G).isomorphisms_iter())
            vt = len({a[0] for a in A}) == n
            w.writerow([d, n * d // 2, i + 1, vt, len(A), " ".join(f"{u+1}-{v+1}" for u, v in G.edges())])
with open("connected_types_k10.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["m", "Connected_types"])
    for m in range(10, 46, 5):
        r = subprocess.run(["geng", "-cu", str(n), f"{m}:{m}"], capture_output=True, text=True).stderr
        w.writerow([m, int(r.split(">Z")[1].split("graphs")[0])])
