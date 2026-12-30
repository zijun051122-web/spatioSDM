"""Generate report.html from the checked paired evaluation rows, offline."""
from pathlib import Path
from base64 import b64encode
import gzip
import json
import sys

sys.dont_write_bytecode = True
from check_tables import load, verify

base = Path(__file__).resolve().parent


def write_report(data, destination):
    # A record contains project, taxon, fold, horizon and area, followed by all
    # available forecasts for that exact key. Do not average incomplete pairs.
    # Scores are compacted only after a full-precision check of every aggregate.
    blocks, subsets = {}, {}
    for study, rows in data.items():
        if study.endswith(("_converged", "_distinct")):
            subsets[study] = sorted({key[:2] for key in rows})
            continue
        records = []
        for key, (_, value) in sorted(rows.items()):
            results = {}
            for model, scores in value.items():
                series = [None if x is None else float(format(x, ".10g")) for x in scores]
                while series and series[-1] is None:
                    series.pop()
                results[model] = series
            records.append([*key, results])
        blocks[study] = records

    template = (base / "report.template").read_text(encoding="utf-8-sig")
    if template.count("%%DATA%%") != 1:
        raise ValueError("Invalid report template")
    buf = json.dumps([blocks, subsets], ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    encoded = b64encode(gzip.compress(buf, compresslevel=9, mtime=0)).decode("ascii")
    with destination.open("w", encoding="utf-8", newline="\n") as f:
        f.write(template.replace("%%DATA%%", encoded))
    print("Report", destination, destination.stat().st_size, "bytes")


if __name__ == "__main__":
    data_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else base / "tables"
    destination = Path(sys.argv[2]) if len(sys.argv) > 2 else base / "report.html"
    data = load(data_dir)
    verify(data_dir, data)
    write_report(data, destination)
