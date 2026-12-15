"""Build the note using pdfLaTeX, then add the running furniture with ReportLab."""
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import os, shutil, subprocess, sys
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader, PdfWriter

def head(page, count, toc):
    part=toc[page-1]
    section=('RESULTS','TWO OBSERVATIONS','SAMPLING','CODE CONSTRUCTION','LOWER BOUNDS','COMPARISONS','SOURCES')[part]
    return section, f"{page:02d}  /  {count:02d}"

def make_furniture(reader):
    memo=BytesIO()
    w,h=map(float,(reader.pages[0].mediabox.width,reader.pages[0].mediabox.height))
    c=Canvas(memo,pagesize=(w,h),invariant=1)
    lm=26*72/25.4
    for index,_ in enumerate(reader.pages):
        title,num=head(index+1,len(reader.pages),[0,1,1,1,2,2,2,3,3,4,4,5,5,6])
        c.setFillColor(HexColor("#006660"))
        c.setFont('Helvetica-Bold',8.1)
        c.drawString(lm,h-45,'GOLDBACH NOTES     /     X73')
        c.drawRightString(w-lm,h-45,title)
        c.setStrokeColor(HexColor("#C1D6D4"))
        c.setLineWidth(.5)
        c.line(lm,h-53,w-lm,h-53)
        c.line(lm,50,w-lm,50)
        c.setFillColor(HexColor("#395465"))
        c.setFont('Helvetica',8.4)
        c.drawString(lm,34,'Research draft     /     16 December 2026')
        c.setFillColor(HexColor("#006660"))
        c.setFont('Helvetica-Bold',8.4)
        c.drawRightString(w-lm,34,num)
        c.setFillColor(HexColor("#008779"))
        c.rect(lm,49.6,(w-2*lm)*(index+1)/len(reader.pages),1.0,fill=1,stroke=0)
        c.showPage()
    c.save()
    return PdfReader(BytesIO(memo.getvalue()))

def main():
    out=Path(sys.argv[1] if len(sys.argv)>1 else 'output/pdf/X73-testing-dense-constraints.pdf').resolve()
    root=Path(__file__).resolve().parent
    env=dict(os.environ,SOURCE_DATE_EPOCH='1797350400',FORCE_SOURCE_DATE='1',TZ='UTC')
    with TemporaryDirectory() as tmp:
        shutil.copy(root/'testing.tex',tmp)
        for _ in range(2):
            cp=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-no-shell-escape',
                               'testing.tex'],cwd=tmp,env=env,stdout=subprocess.PIPE)
            log=cp.stdout.decode('utf8','replace')
            if cp.returncode:
                raise RuntimeError(log[-1200:])
        for text in ['Overfull','undefined references','Missing character','was referenced but does not exist']:
            if text in log:
                raise ValueError([line for line in log.splitlines() if text in line])
        reader=PdfReader(Path(tmp)/'testing.pdf')
        assert len(reader.pages)==14
        writer=PdfWriter(clone_from=reader)
        furniture=make_furniture(reader)
        for base,overlay in zip(writer.pages,furniture.pages):
            base.merge_page(overlay)
        out.parent.mkdir(parents=True,exist_ok=True)
        writer.write(out)
    doc=PdfReader(out)
    assert len(doc.pages)==14
    assert len(doc.outline)>=11
    assert len(doc.named_destinations)>=5
    assert sum(len(p.get('/Annots',[])) for p in doc.pages)>=10
    print(f'{out.name}    {len(doc.pages)} pp, {len(doc.outline)} bookmarks')

if __name__=='__main__':
    main()
