"""Draw the computed polygons and material labels directly at saved instants."""
from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from ..validation.compare import filter_cell
from .model import CUT, OUT, RUNS
from .run import CLOCK

INK, MAIN, BACK, EYE = '#162d42','#146ba0','#d15a22','#138472'
FAINT, GRID = '#657b89','#d2dee6'


@lru_cache(None)
def font(size,bold):
    return ImageFont.truetype('DejaVuSans'+('-Bold' if bold else '')+'.ttf',size)


def canvas(title,time):
    im = Image.new('RGB',(1100,650),'white')
    d = ImageDraw.Draw(im)
    def text(x,y,label,size=16,color=INK,bold=False,anchor='lm'):
        d.text((x,y),label,font=font(size,bold),fill=color,anchor=anchor)
    text(32,32,title,24,INK,True)
    text(1060,32,time,21,INK,True,'rm')
    for x,label,color in ((36,'Main',MAIN),(150,'Backup',BACK),(290,'Tape',EYE)):
        d.line((x,72,x+25,72),color,4)
        text(x+33,72,label,16,color,True)
    return im,d,text


def dot(d,x,y,r,color):
    d.ellipse((x-r,y-r,x+r,y+r),fill=color)


def animate(name,frames):
    images = [im.quantize(96) for im in frames]
    images[0].save(OUT/(name+'.gif'),save_all=True,append_images=images[1:],
                   duration=40,loop=0,optimize=True)


def fall(case,title):
    d = np.load(RUNS/(case+'.npz'))
    nodes,ring,frames = d['nodes'],int(d['ring']),d['frames']
    start = CLOCK[case.split('_')[0]]
    labels,init = d['labels'],d['initial']
    force = filter_cell(d['cell'][:,0])
    def frame(i):
        t = i*.01
        im,draw,text = canvas(title,f'{t-start:+.3f} s from slip')
        text(1060,72,f'A cell   {force[i*10]/1000:.3f} kN     •     41 ms mean',anchor='rm')
        q = frames[i,0]
        def xy(row):
            return 50+20*row[0],124-20*row[2]
        for z in range(0,-10,-2):
            y = 124-20*z
            draw.line((50,y,1050,y),GRID)
            text(41,y,f'{z}',13,FAINT,False,'rm')
        for j in (0,9,3,7,5,4,8):
            color = BACK if j in (4,8) else MAIN if j in (3,7) else INK
            draw.line([xy(q[k]) for k in nodes[j]],color,3)
        for j,b,*_ in init:
            dot(draw,*xy(q[int(b)]),5,EYE)
        body,eye = xy(q[-1]),xy(q[ring])
        draw.line([body,eye],FAINT,1)
        dot(draw,*body,6,INK)
        dot(draw,*eye,4,MAIN)
        text(50,324,'A    •    Elevation in metres    /    Equal scales    /    Black dot marks COM',14,FAINT)
        text(1050,324,'B',14,FAINT,False,'rm')
        text(50,365,'A side    /    Web offset from the moving main chord',17,INK,True)
        text(1050,365,'vertical × 1.9',14,FAINT,False,'rm')
        a,b = q[nodes[3,[0,-1]]]
        def detail(p):
            x = (p[0]-a[0])/(b[0]-a[0])
            return 50+1000*x,439-90*(p[2]-a[2]-x*(b[2]-a[2]))
        draw.line((50,437,1050,437),GRID)
        for j,color in [(3,MAIN),(4,BACK)]:
            draw.line([detail(q[k]) for k in nodes[j]],color,3)
        for j,k,*_ in init[:4]:
            dot(draw,*detail(q[int(k)]),5,EYE)
        text(50,543,'Main label change from equilibrium (mm)',16,INK,True)
        text(1050,543,f'Total sliding distance   {labels[i,:,1].sum():.2f} m',16,EYE,True,'rm')
        for k,shift in enumerate(1000*(labels[i,:,0]-init[:,2])):
            x = 108+126*k
            draw.line((x-54,583,x+54,583),GRID,3)
            draw.line((x,578,x,588),INK,1)
            dot(draw,x+.17*shift,583,6,EYE)
            text(x,611,f'{"AB"[k//4]}{k%4+1}   {shift:+.0f}',15,INK,False,'mm')
        return im
    i = round(start*100)
    animate(case,(frame(k) for k in range(i-100,i+320,2)))


def pulse():
    runs = []
    for case in ('fine0_regular','fine0_i11'):
        with np.load(RUNS/(case+'.npz')) as d:
            runs.append((d['frames'][:600],d['nodes'],d['initial']))
    def frame(i):
        im,draw,text = canvas('A lateral pulse on the occupied line',f'{2*i:04d} ms')
        text(1060,72,'Plan view    /    displacement magnified    /    A on left',16,FAINT,False,'rm')
        for k,(frames,nodes,init) in enumerate(runs):
            y = 183+266*k
            text(44,y-72,['Regular','Irregular    /    seed 11'][k],18,INK,True)
            text(1050,y-72,'Lateral displacement   ±30 mm',14,FAINT,False,'rm')
            q,v = frames[i]
            def xy(p):
                return 50+20*p[0],y-1760*p[1]
            draw.line((50,y,1050,y),GRID)
            for j in (0,9,3,7,5,4,8):
                color = BACK if j in (4,8) else MAIN if j in (3,7) else INK
                draw.line([xy(q[a]) for a in nodes[j]],color,3)
            for j,b,*_ in init:
                dot(draw,*xy(q[int(b)]),4,EYE)
            text(1050,y+66,'Main velocity   ±5 m/s',14,FAINT,False,'rm')
            draw.line((50,y+110,1050,y+110),GRID)
            draw.line([(50+20*q[a,0],y+110-10*v[a,1]) for a in nodes[[0,3,5,7,9]].ravel()],MAIN,2)
        text(50,625,'0.5 J initial kinetic energy    /    120 elements per outer path    /    4 ms between frames',15,FAINT)
        return im
    animate('pulse',(frame(i) for i in range(0,600,2)))


if __name__=='__main__':
    fall('ascent_i11','Ascent release    /    seed 11')
    fall('upper_regular','Upper turn    /    regular spacing')
    pulse()
