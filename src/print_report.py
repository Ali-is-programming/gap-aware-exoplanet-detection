from html import escape
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate,Paragraph,Image,KeepTogether,PageBreak

def pdf(folder,title,sections,sources):
    doc=SimpleDocTemplate(str(folder/"report.pdf"),pagesize=A4,leftMargin=46,rightMargin=46,
        topMargin=64,bottomMargin=54,title=title,author="Gap-aware exoplanet detection")
    ink="#142f44"
    accent="#087571"
    def style(name,size,color,bold=False,after=4):
        return ParagraphStyle(name,fontName="Helvetica-Bold" if bold else "Helvetica",
            fontSize=size,leading=size*1.32,textColor=HexColor(color),spaceAfter=after)
    big=style("title",24,ink,True,12)
    heading=style("head",12,accent,True,3)
    body=style("body",10.5,ink,False,10)
    cite=style("source",10,accent,False,8)
    def frame(c,doc):
        c.setFillColor(HexColor(accent))
        c.setFont("Helvetica-Bold",9)
        c.drawString(52,804,"TESS   /   GAP-AWARE EXOPLANET DETECTION")
        c.setStrokeColor(HexColor("#b6cccf"))
        c.line(52,794,543,794)
        c.line(52,47,543,47)
        c.setFillColor(HexColor(ink))
        c.setFont("Helvetica",9)
        c.drawString(52,31,title)
        c.drawRightString(543,31,f"Research report    /    {doc.page}")
    flow=[Paragraph(title,big),Image(str(folder/"light-curve.png"),485,266.75)]
    for k,v in sections:
        if k=="Search":
            flow.extend([PageBreak(),Paragraph("Candidate measurements",big)])
        if k=="Synthetic injections":
            flow.extend([PageBreak(),Paragraph("Experiment &amp; limitations",big)])
        flow.append(KeepTogether([Paragraph(escape(k),heading),Paragraph(escape(v),body)]))
    flow.extend([PageBreak(),Paragraph("Sources and literature",big),Paragraph("Links open the archived observation, catalog references and research papers. See literature.csv for each study's contribution and limitations.",body)])
    for name,url in sources:
        flow.append(Paragraph(f'<link href="{escape(url)}">{escape(name.replace('ō','o'))}</link>',cite))
    doc.build(flow,onFirstPage=frame,onLaterPages=frame)
