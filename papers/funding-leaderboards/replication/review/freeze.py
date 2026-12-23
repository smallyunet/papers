"""Package the small portfolio inputs and verify source hashes."""

from replay import root, panel, np, pd
from pathlib import Path
from hashlib import sha256

src = Path("..")


def check(p, h):
    assert sha256(p.read_bytes()).hexdigest() == h, p


for f, b in [("panel.sha256", panel), ("value/prices.sha256", root / "value")]:
    for row in (src / "raw" / f).read_text().splitlines():
        h, name = row.split()
        check(b / name, h)
for row in pd.read_csv(src / "raw/deep/inputs.csv").itertuples():
    check(root / "deep/cache" / f"{row.venue}_{row.coin}.json", row.sha256)
print("All archive panel, rate and price hashes match manifests")
for name in ["daily", "other_caps"]:
    z = pd.read_csv(src / "tables" / f"{name}.csv.gz").query(
        "variant=='main' and mode=='pool'"
    )
    z[["sample", "t", "rule", "gross", "turn", "basis", "fund", "signal"]].to_csv(
        f"inputs/{name}.csv", index=False
    )
