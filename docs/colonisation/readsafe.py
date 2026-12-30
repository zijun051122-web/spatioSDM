"""Read the public SAFE census without changing the source workbook."""
import csv, hashlib, pathlib, sys
from openpyxl import load_workbook
root=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else ".")
path=root/"raw/TreeCensus11_20.xlsx"
if hashlib.md5(path.read_bytes()).hexdigest()!="82710486ed4734c879119a27dac174e7":
    raise ValueError("Unexpected SAFE file")
book=load_workbook(path,read_only=True,data_only=True)
sheet=book["Census11_20"]
rows=sheet.iter_rows(min_row=10,max_col=75,values_only=True)
header=next(rows)
fields=[1,3,4,5,10,16,17,18,19,20,21]+list(range(39,75))
with open(root/"work/safe.csv","w",encoding="utf-8",newline="") as out:
    writer=csv.writer(out)
    writer.writerow([header[k] for k in fields])
    for row in rows:
        writer.writerow([row[k] for k in fields])
book.close()
