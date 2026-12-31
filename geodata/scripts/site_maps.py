"""Equal-scale diagnostic sheets. World files register the actual map axes within each PNG."""
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

INK = "#14323b"
GOLD = "#ffda45"
TEAL = "#08716c"
HALO = [effects.withStroke(linewidth=4, foreground="#10232c")]


def draw(folder, rasters, grids, config, parcel, ref):
    p = config["parcel"]
    area = config["proposed_processing_bounds_m"]
    sheets = [
        ("overview","dop","Raster coverage",None),
        ("property_boundary","dop","Property boundary",None),
        ("dgm","dgm","Ground elevation","viridis"),
        ("dom","dom","Surface elevation","viridis"),
        ("hillshade","dgm_shd","Terrain hillshade","gray"),
        ("dom_minus_dgm","dom_minus_dgm","Height above terrain","magma")]
    for index, (name,key,title,cmap) in enumerate(sheets):
        full = name == "overview"
        src = rasters["dgm" if key=="dom_minus_dgm" else key]
        data, valid = grids[key]
        w,s,e,n = src["bounds"]
        x0,y0,x1,y1 = config["shared_bounds_m"] if full else area
        dx,dy = src["resolution_m"]
        # Read through the outer edges of partial pixels without stretching them.
        a,b = int(np.floor((x0-w)/dx)), int(np.ceil((x1-w)/dx))
        c,d = int(np.floor((n-y1)/dy)), int(np.ceil((n-y0)/dy))
        extent = (w+a*dx, w+b*dx, n-d*dy, n-c*dy)
        z = data[c:d,a:b]
        mask = ~valid[c:d,a:b]
        if z.ndim == 2:
            z = np.ma.array(z, mask=mask)
        elif mask.any():
            z = np.dstack((z, (~mask).astype("uint8")*255))
        bar = key in ("dgm","dom","dom_minus_dgm")
        width = 10 if full else 5.7
        height = width*(y1-y0)/(x1-x0)
        fw, fh = width + (2.12 if bar else 1.48), height+2.25
        fig = plt.figure(figsize=(fw,fh),dpi=180,facecolor="#fbfaf6")
        ax = fig.add_axes([1.02/fw,1.1/fh,width/fw,height/fh])
        def label(y, text, size, color=INK, bold=False):
            fig.text(1.02/fw, y/fh, text, color=color, fontsize=size,
                     fontweight="bold" if bold else "normal")
        label(fh-.30, f"{index+1:02}    /    KG {p['kg']}   {p['name'] or ''}     •     GST {p['gnr']}", 10, TEAL, True)
        label(fh-.68, title, 19, INK, True)
        source = "RGB orthophoto" if key=="dop" else "DOM − DGM" if key=="dom_minus_dgm" else key.upper().replace("_"," ")
        label(fh-.94, f"{source}   /   {src['year_label']}   /   {dx:g} m grid   /   EPSG:{src['epsg']}", 10)
        im = ax.imshow(z, extent=extent, origin="upper", interpolation="antialiased" if full else "nearest",
                       cmap=cmap, aspect="equal")
        if bar:
            cb = fig.colorbar(im, cax=fig.add_axes([(width+1.24)/fw,1.1/fh,.15/fw,height/fh]))
            cb.ax.set_title("m",color=INK, fontsize=10)
            cb.ax.tick_params(labelsize=8,colors=INK)
            cb.outline.set_visible(False)
        if full:
            ax.plot([w,e,e,w,w],[s,s,n,n,s],color="#4bf2ed",lw=5,zorder=3)
            ax.annotate(f"  {p['gnr']}  ", (p["centroid_e"], p["centroid_n"]),
                        xytext=(55,-30), textcoords="offset points", color=INK, weight="bold",
                        bbox=dict(boxstyle="round,pad=.35",fc=GOLD,ec=INK),
                        arrowprops=dict(arrowstyle="-",color=GOLD,lw=2))
        polys = [parcel] if parcel.GetGeometryName()=="POLYGON" else parcel
        for polygon in polys:
            for ring in polygon:
                xy = np.array(ring.GetPoints())
                ax.plot(xy[:,0],xy[:,1],lw=1.8,color=GOLD,path_effects=HALO)
        ax.set(xlim=(x0,x1),ylim=(y0,y1),xlabel="Easting (m)",ylabel="Northing (m)")
        ax.ticklabel_format(style="plain",useOffset=False)
        for axis in (ax.xaxis,ax.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=6,integer=True))
            axis.label.set_color(INK)
        ax.tick_params(colors=INK,labelsize=9)
        for spine in ax.spines.values():
            spine.set_color(INK)
        length = 200 if full else 20
        bx,by = x0+.05*(x1-x0),y0+.045*(y1-y0)
        ax.plot([bx,bx+length],[by,by],lw=3,color="white",solid_capstyle="butt",
                path_effects=[effects.withStroke(linewidth=5, foreground=INK)])
        ax.text(bx+length/2, by+.014*(y1-y0), f"{length} m", ha="center",
                color="white",weight="bold",path_effects=HALO)
        ax.text(.93,.94,"N",transform=ax.transAxes,color="white",ha="center",weight="bold",path_effects=HALO)
        ax.annotate("", xy=(.93,.935), xytext=(.93,.865), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="simple",fc="white",ec=INK,mutation_scale=20))
        label(.34,"Gold outlines the parcel.  " + (
            "Cyan marks the photo and both hillshades. DGM and DOM extend 0.25 m farther on each side."
            if full else "All five rasters cover this view. The arrow shows grid north."),8.5,INK)
        label(.13,"Land Tirol  /  BEV     •     CC BY 4.0     •     GIS reference only",8,TEAL)
        fig.savefig(folder/f"{name}.png",dpi=fig.dpi)
        # World files refer to the centre of the upper-left image pixel including margins.
        px, py = ax.transData.inverted().transform((.5,fig.canvas.get_width_height()[1]-.5))
        scale = (x1-x0)/ax.bbox.width
        np.savetxt(folder/f"{name}.pgw",[scale,0,0,-scale,px,py],fmt="%.12f")
        (folder/f"{name}.prj").write_text(ref.ExportToWkt()+"\n", encoding="utf-8")
        # GDAL's PNG reader honours .pgw but needs PAM for the projection.
        pam = ET.Element("PAMDataset")
        axes = ",".join(map(str, ref.GetDataAxisToSRSAxisMapping()))
        ET.SubElement(pam, "SRS", dataAxisToSRSAxisMapping=axes).text = ref.ExportToWkt()
        ET.ElementTree(pam).write(folder/f"{name}.png.aux.xml", encoding="utf-8")
        plt.close(fig)
