"""Generate the two hidden populations and all six histograms from counts."""
# SPDX-License-Identifier: MIT
from collections import Counter
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
c=canvas.Canvas("omission.pdf",pagesize=(454,168),invariant=1)
c.setAuthor("Edgar Uribe")
c.setTitle("One missing direction in dimension four")
ink='#142F47'
blue='#126168'
orange='#984321'
def text(x,y,s,n=9,color=ink,bold=False):
    c.setFillColor(HexColor(color))
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',n)
    c.drawCentredString(x,y,s)
def box(x,y,w,h,color):
    c.setFillColor(HexColor(color))
    c.rect(x,y,w,h,stroke=0,fill=1)
def pop(z): return [(x,z) for x in range(4)]
for j,(z0,color) in enumerate([(0,blue),(2,orange)]):
    offset=18+116*j
    text(offset+44,151,['A    F = 1/4','B    F = 0'][j],10,color,True)
    for x in range(4):
        text(offset+11+22*x,118,str(x))
        text(offset-9,96-22*x,str(x))
        for z in range(4):
            on=(x,z) in pop(z0)
            box(offset+22*x,89-22*z,21,21,color if on else '#E8EEF2')
            if on: text(offset+10.5+22*x,96-22*z,'1/4',9,'#ffffff',True)
    text(offset+43,134,'x',9)
    text(offset-9,118,'z',9,ink,True)
settings=[(0,1),(1,1),(1,2),(1,3),(2,1),(1,0)]
text(346,151,'Outcome differences',10,ink,True)
text(269,130,'Direction',9)
for i in range(4): text(312+36*i,130,str(i))
for j,(a,b) in enumerate(settings):
    y=110-j*18
    if j==5:box(236,y-4,217,17,'#FAE8DD')
    text(269,y,'(%d, %d)'%(a,b),9,ink,True)
    A,B=[Counter((a*z-b*x)%4 for x,z in pop(z0)) for z0 in (0,2)]
    assert (A!=B)==(j==5)
    for k in range(4):
        for t,dist in enumerate([A,B]):
            box(298+k*36,y+5-t*6,28,4,'#DDE5EA')
            box(298+k*36,y+5-t*6,7*dist[k],4,[blue,orange][t])
text(119,4,'Bell populations',9)
text(346,4,'Bottom row omitted',9,orange,True)
c.showPage()
c.save()
