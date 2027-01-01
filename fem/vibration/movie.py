"""Two synchronized projections of the computed nodal paths, at 25 frames/s."""
import numpy as np
from PIL import Image, ImageDraw, ImageFont

from .model import OUT, RUNS, Modes, build

INK, MAIN, BACK, END, TAPE, RING, BODY = (
    '#162b44','#1763a5','#c6521d','#088370','#8c39b2','#19233c','#bd285a')
WHITE = '#ffffff'
FONT = ImageFont.truetype('DejaVuSans.ttf',14)
BOLD = ImageFont.truetype('DejaVuSans-Bold.ttf',16)


def draw(im,m,q,s,y,title):
    pen = ImageDraw.Draw(im)
    pen.rounded_rectangle((14,y,986,y+256),radius=10,fill=WHITE)
    pen.text((30,y+9),title,INK,font=BOLD)
    pen.text((551,y+10),'PERSPECTIVE',INK,font=FONT,anchor='ra')
    pen.text((960,y+164),'PLAN   /   +y up',INK,font=FONT,anchor='ra')
    for plan in [False,True]:
        def project(p):
            x,h,z = (np.array(p)-[25,0,0]).T
            if plan:
                return np.column_stack([500+18*x,y+211-18*h])
            # Oblique camera with 72 m eye distance, looking down by 33 degrees.
            depth = .23*x+.973*h
            scale = 17*72/(72+.839*depth-.545*z)
            return np.column_stack([500+scale*(.973*x-.23*h),
                                    y+67-scale*(.545*depth+.839*z)])
        def line(p,c,w=1):
            pen.line(list(map(tuple,project(p))),fill=c,width=w,joint='curve')
        for x in range(0,51,5):
            line([[x,-1.7,0],[x,1.7,0]],'#e4e9ef')
        line([[0,0,0],[50,0,0]],'#cad6e0')
        for j,c,w in [(4,BACK,3),(8,BACK,3),(3,MAIN,2),(5,MAIN,3),(7,MAIN,2),
                      (0,END,6),(9,END,6)]:
            line(q[m.nodes[j]],c,w)
        for label,(j,b,*_) in zip(s,m.tapes):
            u = label/m.rest[int(j),0]
            i = min(int(u),m.n-1)
            a,h = q[m.nodes[int(j),i:i+2]]
            points = [a+(u-i)*(h-a),q[int(b)]]
            line(points,TAPE,2)
            x,z = project(points).mean(axis=0)
            pen.rectangle((x-2,z-3,x+2,z+3),fill=TAPE)
        for i in [-3,-2]:
            x,z = project(q[i])[0]
            pen.rectangle((x-4,z-5,x+4,z+5),fill=INK)
        line(q[[m.ring,-1]],BODY,2)
        for i,r,c in [(-1,7,BODY),(m.ring,3,RING)]:
            x,z = project(q[i])[0]
            pen.ellipse((x-r,z-r,x+r,z+r),outline=c,width=2,fill=WHITE if i==-1 else c)


def render(name,title,frames):
    images = []
    for label,lines in frames:
        im = Image.new('RGB',(1000,632),'#edf2f7')
        pen = ImageDraw.Draw(im)
        pen.text((27,14),title,INK,font=BOLD)
        pen.text((967,15),label,INK,font=FONT,anchor='ra')
        for i,(m,q,s,text) in enumerate(lines):
            draw(im,m,q,s,46+268*i,text)
        for i,(key,c) in enumerate(zip(['Main + centre','Backup','Bungees','Tape eyes','Ring','Walker'],
                                       [MAIN,BACK,END,TAPE,RING,BODY])):
            x = 40+159*i
            pen.rectangle((x,595,x+12,607),fill=c)
            pen.text((x+19,592),key,INK,font=FONT)
        images.append(im.convert('P',palette=Image.Palette.ADAPTIVE,colors=96))
    images[0].save(OUT/(name+'.gif'),save_all=True,append_images=images[1:],loop=0,duration=40)


def shapes(ids):
    d = Modes(build(11),limit=6)
    for k in range(75):
        lines = []
        for i in ids:
            shape = d.phi[:,:,i]
            q = d.m.q+1.3*np.sin(2*np.pi*k/75)*shape/np.linalg.norm(shape,axis=1).max()
            lines.append((d.m,q,d.m.tapes[:,2],f'Mode {i}    /    {d.f[i]:.4f} Hz'))
        yield f'Phase {360*k/75:03.0f}°    /    peak vector scaled to 1.30 m',lines


def pulse():
    runs = []
    for seed in [0,11]:
        with np.load(RUNS/f'pulse_{seed}.npz') as data:
            runs.append((build(seed,n=40),data['frames'][:500,0],data['labels'][:500,:,0]))
    for k in range(0,500,5):
        yield f'{k*.004:4.2f} s    /    displacement × 35    /    half speed',[
            (m,q[0]+35*(q[k]-q[0]),s[k],label)
            for (m,q,s),label in zip(runs,['Regular','Irregular    /    seed 11'])]


if __name__=='__main__':
    render('walker','Seed 11    /    walker modes',shapes([0,1]))
    render('loops','Seed 11    /    local and mixed modes',shapes([2,83]))
    render('pulse','Lateral impulse    /    0.50 J',pulse())
