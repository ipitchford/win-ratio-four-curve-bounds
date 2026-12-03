"""Download the WinKM graph coordinates and risk tables used by the analyses.

From the bundle root:  python code/fetch_winkm_inputs.py [--source-dir DIR]

The WinKM repository (L. Mao) carries no licence, so its files are not
redistributed with this package. This script fetches them from the pinned
commit, checks each file's git blob identifier, and stores them under
data/coordinates/ and data/escort1st/. With --source-dir, files already
present in DIR (named as upstream) are used instead of the network.
Standard library only.
"""
from argparse import ArgumentParser
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen
import hashlib
import sys

ROOT = Path(__file__).resolve().parents[1]
COMMIT = "18b474ceba470be2b9048bd17b9d5e5b8b675c15"
FILES = [  # (upstream path, local path, git blob id)
    ("data/Colon/colon_os.csv", "data/coordinates/colon_os.csv", "05d79643b4279f24011cf6bf7a70c5de97b23464"),
    ("data/Colon/colon_rfs.csv", "data/coordinates/colon_rfs.csv", "eec56ea815e83b992208ce04425ae9fedf152111"),
    ("data/Colon/risk_table.csv", "data/coordinates/colon_risk_table.csv", "19a446650e14b2d2c503f68ff3ec369a835b1a4e"),
    ("data/HF-ACTION/hfaction_os.csv", "data/coordinates/hfaction_os.csv", "8ab5b2239569cc0293ac2925a76c84b859ca3ae8"),
    ("data/HF-ACTION/hfaction_hfs.csv", "data/coordinates/hfaction_hfs.csv", "d52e348fee9fd9a6811cf91b7bcec56c4442e951"),
    ("data/HF-ACTION/risk_table.csv", "data/coordinates/hfaction_risk_table.csv", "facec6143b6899116890e764c961a14f331ebc2a"),
    ("data/Camrelizumab Luo 2021 - JAMA/camrelizumab_os.csv", "data/escort1st/camrelizumab_os.csv",
     "deee75971b6035f15f645badf4a8909cdf75724d"),
    ("data/Camrelizumab Luo 2021 - JAMA/camrelizumab_pfs.csv", "data/escort1st/camrelizumab_pfs.csv",
     "c5a85e0efb7d27e5b191a6597683d51689fe99f2"),
    ("data/Camrelizumab Luo 2021 - JAMA/risk_table.csv", "data/escort1st/risk_table.csv",
     "e7fe07d6b7271c9882fbc11e3161c145763dd204"),
]


def blob_id(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    args = parser.parse_args()
    for upstream, local, blob in FILES:
        target = ROOT / local
        if target.exists() and blob_id(target.read_bytes()) == blob:
            continue
        if args.source_dir and (args.source_dir / upstream).exists():
            data = (args.source_dir / upstream).read_bytes()
        else:
            url = f"https://raw.githubusercontent.com/lmaowisc/winkm/{COMMIT}/{quote(upstream)}"
            data = urlopen(url, timeout=60).read()
        if blob_id(data) != blob:
            sys.exit(f"FAIL: {upstream} does not match the pinned WinKM blob")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    print(f"PASS: {len(FILES)} WinKM input files present and verified at commit {COMMIT[:7]}.")


if __name__ == "__main__":
    main()
