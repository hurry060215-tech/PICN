"""Optional submission QA. Requires Pillow, pypdf and pdftoppm; no fitted model is run."""
import argparse
from collections import Counter
import hashlib, json, subprocess
from pathlib import Path
from xml.etree import ElementTree as ET
import pandas as pd
from pypdf import PdfReader
from PIL import Image,ImageDraw,ImageChops

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--results",type=Path,required=True);ap.add_argument("--render",type=Path,required=True)
    ap.add_argument("--submitted",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    lock=pd.read_csv(Path(__file__).with_name("submission_figure_identity.tsv"),sep="\t").set_index("figure")
    info=json.loads((a.results/"replay.json").read_text())
    checks=[];sheet=Image.new("RGB",(1050,730),"#e4e6e7")
    for j,i in enumerate((1,3,4)):
        name=f"Figure{i}";orig=a.submitted/(name+".pdf");current=a.results/"figures"/(name+".pdf")
        assert hashlib.sha256(orig.read_bytes()).hexdigest()==lock.at[i,"sha256"]
        src=PdfReader(orig).pages[0];pdf=PdfReader(current)
        assert len(pdf.pages)==1 and src.mediabox==pdf.pages[0].mediabox
        labels=src.extract_text().split()
        assert labels==pdf.pages[0].extract_text().split(),name
        tags=Counter(e.tag.split("}")[-1] for e in ET.parse(current.with_suffix(".svg")).iter())
        assert tags["text"]>0
        im=Image.open(current.with_suffix(".png"))
        pair=Image.open(a.render/"figures"/(name+".png"));assert im.size==pair.size
        assert abs(im.info["dpi"][0]-600)<.1
        h=ImageChops.difference(im.convert("RGB"),pair.convert("RGB")).histogram()
        mae=sum((k%256)*n for k,n in enumerate(h))/(im.width*im.height*3)
        stats=[v for v in info["tables"].values() if v["figure"]==i]
        checks.append(dict(figure=i,tables=len(stats),rows=sum(v["rows"] for v in stats),max_abs_error=max(v["max_abs_diff"] for v in stats),
            matching_PDF_text_tokens=len(labels),width_pt=float(src.mediabox.width),height_pt=float(src.mediabox.height),
            svg_text=tags["text"],svg_image=tags["image"],png_dpi=im.info["dpi"][0],render_vs_results_RGB_MAE=mae))
        for k,(label,path) in enumerate([("submission",orig),("replay",current)]):
            prefix=a.out/f"{label}{i}"
            subprocess.run(["pdftoppm","-scale-to","1100","-png",str(path),str(prefix)],check=True,stderr=subprocess.DEVNULL)
            tile=Image.open(str(prefix)+"-1.png").convert("RGB");tile.thumbnail((344,332))
            x,y=j*350,k*365;sheet.paste(tile,(x,y));ImageDraw.Draw(sheet).text((x+3,y+336),f"{label}: Figure {i}",fill="black")
    pd.DataFrame(checks).to_csv(a.out/"checks.tsv",sep="\t",index=False)
    sheet.save(a.out/"submitted_vs_replay.jpg")
if __name__=="__main__":main()

