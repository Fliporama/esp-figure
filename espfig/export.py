"""`render --html` and `render --movie`: the ESP map as an interactive page and as a rotating GIF."""
import base64, html, json
import numpy as np

HTML = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>@TITLE@</title>
<style>
body{margin:0;font:15px system-ui,sans-serif;color:#111;background:#fff;display:flex;flex-direction:column;height:100vh}
#box{position:relative;flex:1;min-height:0}
canvas{position:absolute;width:100%;height:100%;touch-action:none;cursor:grab}
#bar{position:absolute;right:88px;top:22%;width:26px;height:56%}
#bar b{position:absolute;bottom:100%;right:-50px;margin-bottom:12px;font-weight:400;white-space:nowrap}
#bar span{position:absolute;left:32px;transform:translateY(50%);font-variant-numeric:tabular-nums}
#tip{position:absolute;display:none;pointer-events:none;background:#fffe;border:1px solid #999;border-radius:4px;padding:3px 7px;white-space:nowrap}
#ctl{position:absolute;left:12px;top:10px;display:flex;gap:10px;align-items:center;flex-wrap:wrap}
footer{padding:8px 14px;border-top:1px solid #ddd;font-size:13px;max-height:24vh;overflow:auto}
</style></head><body>
<div id="box"><canvas id="c" tabindex="0" aria-label="3D electrostatic potential map; arrow keys rotate"></canvas>
<div id="ctl"><select id="style" aria-label="colour style"></select>
<label>surface <input id="op" type="range" min="0" max="1" step="0.05"></label>
<button id="reset">reset view</button> <code id="view"></code></div>
<div id="bar"><b>ESP (a.u.)</b></div><div id="tip"></div></div>
<footer>Drag to rotate, wheel to zoom, hover for the ESP value. The <code>--view</code> text is for <code>render</code>: it gives the
same viewing direction (the picture may be turned in its plane).<br>@CAPTION@</footer>
<script>
const D=@DATA@;
const $=i=>document.getElementById(i),cv=$("c"),gl=cv.getContext("webgl2",{antialias:true,alpha:false,preserveDrawingBuffer:true});
if(!gl)$("tip").style.display="block",$("tip").textContent="This page needs WebGL 2.";
const buf=(s,T)=>new T(Uint8Array.from(atob(s),c=>c.charCodeAt(0)).buffer);
const P=buf(D.points,Float32Array),V=buf(D.esp,Float32Array),F=buf(D.faces,Uint32Array);
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]],dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],
 cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],unit=a=>{const l=Math.hypot(...a);return a.map(x=>x/l)};
const at=i=>[P[3*i],P[3*i+1],P[3*i+2]];
// surface normals: mean of the unit normals of the triangles around a vertex
const N=new Float32Array(P.length);
for(let t=0;t<F.length;t+=3){const a=at(F[t]),n=cross(sub(at(F[t+1]),a),sub(at(F[t+2]),a)),l=Math.hypot(...n)||1;
 for(let k=0;k<3;k++)for(let x=0;x<3;x++)N[3*F[t+k]+x]+=n[x]/l}
// balls and sticks as one mesh; per vertex: position, normal, colour, specular strength and power
const mp=[],mn=[],mc=[],ms=[],mi=[];
function grid(nu,nv,f,col,spec){const o=mp.length/3;
 for(let i=0;i<=nu;i++)for(let j=0;j<=nv;j++){const [p,n]=f(i/nu,j/nv);mp.push(...p);mn.push(...n);mc.push(...col);ms.push(...spec)}
 for(let i=0;i<nu;i++)for(let j=0;j<nv;j++){const a=o+i*(nv+1)+j,b=a+nv+1;mi.push(a,b,a+1,b,b+1,a+1)}}
for(const [x,y,z,r,c] of D.atoms)grid(24,32,(u,v)=>{const t=Math.PI*u,q=2*Math.PI*v,n=[Math.sin(t)*Math.cos(q),Math.sin(t)*Math.sin(q),Math.cos(t)];
 return [[x+r*n[0],y+r*n[1],z+r*n[2]],n]},c,[0.8,40]);
for(const [m,d,r,h,c,s] of D.rods){const w=unit(d),e=unit(cross(w,Math.abs(w[0])<.9?[1,0,0]:[0,1,0])),g=cross(w,e);
 grid(1,24,(u,v)=>{const q=2*Math.PI*v,n=e.map((x,k)=>Math.cos(q)*x+Math.sin(q)*g[k]);return [m.map((x,k)=>x+r*n[k]+(u-.5)*h*w[k]),n]},c,s)}
const VS=`#version 300 es
in vec3 p,n,col;in vec2 sp;in float v;uniform mat3 R;uniform vec3 C;uniform float dist,f,asp;
out vec3 q,m,c;out vec2 s;out float e;
void main(){q=R*(p-C);q.z-=dist;m=R*n;c=col;s=sp;e=v;float a=.05*dist,b=4.*dist;
gl_Position=vec4(q.x*f/asp,q.y*f,(q.z*(a+b)+2.*a*b)/(a-b),-q.z);}`;
const FS=`#version 300 es
precision highp float;in vec3 q,m,c;in vec2 s;in float e;uniform bool surf;uniform float lim,op;uniform sampler2D lut;
uniform vec3 L[@NL@],I[@NL@];out vec4 o;
void main(){vec3 n=normalize(m),w=normalize(-q);if(dot(n,w)<0.)n=-n;
vec3 a=surf?texture(lut,vec2(clamp((e+lim)/(2.*lim),0.,1.)*255./256.+.5/256.,.5)).rgb:c,d=vec3(0),h=vec3(0);
for(int i=0;i<@NL@;i++){float x=max(0.,dot(n,L[i]));d+=x*I[i];if(!surf&&x>0.)h+=s.x*pow(max(0.,dot(reflect(-L[i],n),w)),s.y)*I[i];}
o=vec4(min(a*d+h,1.),surf?op:1.);}`;
const pr=gl.createProgram();
for(const [t,s] of [[gl.VERTEX_SHADER,VS],[gl.FRAGMENT_SHADER,FS]]){const h=gl.createShader(t);gl.shaderSource(h,s);gl.compileShader(h);
 if(!gl.getShaderParameter(h,gl.COMPILE_STATUS))throw gl.getShaderInfoLog(h);gl.attachShader(pr,h)}
gl.linkProgram(pr);gl.useProgram(pr);
const U=n=>gl.getUniformLocation(pr,n);
function mesh(attrs,idx){const a=gl.createVertexArray();gl.bindVertexArray(a);
 for(const [n,s,d] of attrs){const l=gl.getAttribLocation(pr,n);if(l<0)continue;gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer());
  gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(d),gl.STATIC_DRAW);gl.enableVertexAttribArray(l);gl.vertexAttribPointer(l,s,gl.FLOAT,false,0,0)}
 gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,gl.createBuffer());gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,new Uint32Array(idx),gl.STATIC_DRAW);return [a,idx.length]}
const mol=mesh([["p",3,mp],["n",3,mn],["col",3,mc],["sp",2,ms]],mi),srf=mesh([["p",3,P],["n",3,N],["v",1,V]],F);
gl.bindTexture(gl.TEXTURE_2D,gl.createTexture());
for(const k of [gl.TEXTURE_MIN_FILTER,gl.TEXTURE_MAG_FILTER])gl.texParameteri(gl.TEXTURE_2D,k,gl.NEAREST);
let R,zoom,st=D.styles[0];
const reset=()=>{R=D.camera.R.map(r=>[...r]);zoom=1};
function draw(){const r=devicePixelRatio||1,w=cv.clientWidth,h=cv.clientHeight;
 if(cv.width!=Math.round(w*r)||cv.height!=Math.round(h*r)){cv.width=Math.round(w*r);cv.height=Math.round(h*r)}
 gl.viewport(0,0,cv.width,cv.height);gl.clearColor(1,1,1,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);gl.enable(gl.DEPTH_TEST);
 gl.uniformMatrix3fv(U("R"),true,R.flat());gl.uniform3fv(U("C"),D.camera.centre);gl.uniform1f(U("dist"),D.camera.dist);
 gl.uniform1f(U("f"),focal());gl.uniform1f(U("asp"),w/h);gl.uniform1f(U("lim"),st.lim);gl.uniform1f(U("op"),+$("op").value);
 gl.uniform3fv(U("L"),D.lights.flatMap(l=>l[0]));gl.uniform3fv(U("I"),D.lights.flatMap(l=>l[1]));
 gl.disable(gl.BLEND);gl.depthFunc(gl.LESS);gl.uniform1i(U("surf"),0);
 gl.bindVertexArray(mol[0]);gl.drawElements(gl.TRIANGLES,mol[1],gl.UNSIGNED_INT,0);
 // only the surface layer nearest the viewer, as in the PNG: first its depth, then its colour where the depth is equal
 gl.uniform1i(U("surf"),1);gl.bindVertexArray(srf[0]);
 if(+$("op").value>0){gl.colorMask(false,false,false,false);gl.drawElements(gl.TRIANGLES,srf[1],gl.UNSIGNED_INT,0);gl.colorMask(true,true,true,true);
 gl.depthFunc(gl.EQUAL);gl.enable(gl.BLEND);gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);gl.drawElements(gl.TRIANGLES,srf[1],gl.UNSIGNED_INT,0)}
 $("view").textContent="--view="+R[2].map(x=>x.toFixed(2)).join(",")}
const focal=()=>zoom*D.camera.f*Math.min(1,cv.clientWidth/cv.clientHeight/1.6);   // narrow window: keep the full width of the PNG
function turn(dx,dy){const c=Math.cos,s=Math.sin,A=[[c(dx),0,s(dx)],[s(dy)*s(dx),c(dy),-s(dy)*c(dx)],[-c(dy)*s(dx),s(dy),c(dy)*c(dx)]];
 R=A.map(a=>[0,1,2].map(j=>a[0]*R[0][j]+a[1]*R[1][j]+a[2]*R[2][j]));
 R[2]=unit(R[2]);R[0]=unit(cross(R[1],R[2]));R[1]=cross(R[2],R[0]);draw()}   // no drift from rounding
function probe(x,y){   // ray from the camera through the pixel; the nearest triangle hit gives V by interpolation
 const w=cv.clientWidth,h=cv.clientHeight,f=focal(),v=[(2*x/w-1)*w/h/f,(1-2*y/h)/f,-1],g=[0,1,2].map(j=>v[0]*R[0][j]+v[1]*R[1][j]+v[2]*R[2][j]),
  o=D.camera.centre.map((c,j)=>c+D.camera.dist*R[2][j]);let best=1e9,val=null;
 for(let t=0;t<F.length;t+=3){const a=at(F[t]),e=sub(at(F[t+1]),a),k=sub(at(F[t+2]),a),p=cross(g,k),d=dot(e,p);if(Math.abs(d)<1e-14)continue;
  const s=sub(o,a),u=dot(s,p)/d;if(u<0||u>1)continue;const q=cross(s,e),z=dot(g,q)/d;if(z<0||u+z>1)continue;const T=dot(k,q)/d;
  if(T>0&&T<best){best=T;val=V[F[t]]*(1-u-z)+V[F[t+1]]*u+V[F[t+2]]*z}}
 if(val===null)return null;
 const p=o.map((c,j)=>c+best*g[j]);let n="",m=1e9;for(const a of D.atoms){const d=Math.hypot(...sub(p,a));if(d<m){m=d;n=a[5]}}
 return [val,n]}
let drag=null;
cv.onpointerdown=e=>{drag=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId);$("tip").style.display="none"};
cv.onpointerup=cv.onpointercancel=()=>drag=null;
cv.onpointerleave=()=>$("tip").style.display="none";
cv.onpointermove=e=>{if(drag){turn((e.clientX-drag[0])*.008,(e.clientY-drag[1])*.008);drag=[e.clientX,e.clientY];return}
 const b=cv.getBoundingClientRect(),x=e.clientX-b.left,y=e.clientY-b.top,r=+$("op").value>0&&probe(x,y),t=$("tip");t.style.display=r?"block":"none";
 if(r){t.textContent=`${r[0]>=0?"+":"\u2212"}${Math.abs(r[0]).toFixed(4)} a.u. (${r[0]>=0?"+":"\u2212"}${Math.abs(r[0]*627.5095).toFixed(1)} kcal/mol), nearest atom ${r[1]}`;
  t.style.left=Math.min(x+14,b.width-t.offsetWidth-4)+"px";t.style.top=Math.max(4,y-34)+"px"}};
cv.addEventListener("wheel",e=>{e.preventDefault();zoom=Math.min(8,Math.max(.3,zoom*Math.exp(-e.deltaY*.001)));draw()},{passive:false});
cv.onkeydown=e=>{const k={ArrowLeft:[-.1,0],ArrowRight:[.1,0],ArrowUp:[0,-.1],ArrowDown:[0,.1]}[e.key];if(k){e.preventDefault();turn(...k)}};
$("reset").onclick=()=>{reset();draw()};$("op").value=D.opacity;$("op").oninput=draw;onresize=draw;
function pick(i){st=D.styles[i];const l=buf(st.lut,Uint8Array);
 gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,256,1,0,gl.RGBA,gl.UNSIGNED_BYTE,l);const b=$("bar");
 b.style.background="linear-gradient(to top,"+Array.from({length:52},(_,j)=>`rgb(${l.slice(20*j,20*j+3)})`).join()+")";
 b.querySelectorAll("span").forEach(s=>s.remove());
 for(let j=0;j<5;j++){const s=document.createElement("span"),v=st.lim*(j/2-1);s.style.bottom=25*j+"%";s.textContent=(v<0?"\u2212":"")+Math.abs(v).toFixed(3);b.append(s)}
 draw()}
D.styles.forEach((s,i)=>$("style").add(new Option(s.name,i)));$("style").onchange=e=>pick(+e.target.value);
reset();pick(0);
</script></body></html>
"""


def _rgb(color):
    from matplotlib.colors import to_rgb
    return [round(c, 4) for c in to_rgb(color)]


def write_html(path, title, caption, surf, atoms, rods, styles, opacity, camera, lights):
    """One self-contained page (no download, works offline): same surface, colours, limits, camera and lights as the PNG.
    PyVista's own export needs the package trame, hence this small WebGL viewer.
    atoms: (symbol, centre, radius, colour, label); rods: figures.sticks(); styles: (name, limit, colour map)."""
    s = surf.triangulate()
    b64 = lambda a, t: base64.b64encode(np.ascontiguousarray(a, dtype=t).tobytes()).decode()
    centre, eye, up = (np.array(v, float) for v in (camera.focal_point, camera.position, camera.up))
    z = (eye - centre) / np.linalg.norm(eye - centre)
    x = np.cross(up, z) / np.linalg.norm(np.cross(up, z))
    num = lambda v: [round(float(c), 5) for c in v]
    data = dict(points=b64(s.points, "<f4"), esp=b64(s["esp"], "<f4"), faces=b64(s.faces.reshape(-1, 4)[:, 1:], "<u4"),
                atoms=[[*num(c), r, _rgb(col), lab] for _, c, r, col, lab in atoms],
                rods=[[num(c), num(d), r, float(h), _rgb(col), [0.6, 100] if n != 16 else [0, 1]] for c, d, r, h, col, n in rods],
                styles=[dict(name=n, lim=lim, lut=b64((cm(np.arange(256)) * 255).round(), "u1")) for n, lim, cm in styles],
                opacity=opacity, camera=dict(centre=num(centre), dist=float(camera.distance), R=[num(x), num(np.cross(z, x)), num(z)],
                                             f=1 / np.tan(np.radians(camera.view_angle / 2))),
                lights=[[num(np.array(l.position) / np.linalg.norm(l.position)), num(np.array(l.diffuse_color.float_rgb) * l.intensity)]
                        for l in lights])
    page = HTML.replace("@TITLE@", html.escape(title)).replace("@NL@", str(len(lights))).replace("", "")
    page = page.replace("@CAPTION@", html.escape(caption)).replace("@DATA@", json.dumps(data).replace("</", "<\\/"))
    path.write_text(page, encoding="utf-8")


def write_movie(path, molecule, surf, cmap, lim, opacity, bar, camera, frames=48, ms=90, width=800):
    """One full turn about the picture's vertical axis as a looping GIF. The camera keeps its distance and the last frame
    is one step before the first, so the loop has no jump. Only the surface layer nearest the camera is drawn, per pixel:
    molecule and surface are rendered apart and joined by depth (the PNG's per-triangle method takes seconds a frame)."""
    import pyvista as pv
    from PIL import Image
    win = (2 * width, 2 * width * 5 // 8)      # drawn twice as large, then halved: smooth edges
    pts = np.asarray(surf.points)
    centre = (pts.max(0) + pts.min(0)) / 2
    z = np.array(camera.position) - np.array(camera.focal_point)
    z, up = z / np.linalg.norm(z), np.array(camera.up) / np.linalg.norm(camera.up)
    up = up - (up @ z) * z
    up /= np.linalg.norm(up)
    x = np.cross(up, z)
    h = (pts - centre) @ up
    r = np.linalg.norm(pts - centre - np.outer(h, up), axis=1)
    dist = 5.0 * np.sqrt(r ** 2 + h ** 2).max()
    # the largest sideways and vertical reach over the whole turn must fit: 86 % of the width (rest: colour bar), all the height
    t = 1.05 * max((abs(h) / (dist - r)).max(), (r / np.sqrt(dist ** 2 - r ** 2)).max() / (0.86 * 1.6))
    plots = [pv.Plotter(off_screen=True, window_size=win) for _ in range(3)]
    for p in plots:
        p.set_background("white")
    molecule(plots[0])
    plots[1].add_mesh(surf, scalars="esp", cmap=cmap, clim=(-lim, lim), smooth_shading=True, specular=0.0, show_scalar_bar=False)
    plots[2].add_mesh(surf, scalars="esp", cmap=cmap, clim=(-lim, lim), opacity=0.0, scalar_bar_args=bar)
    legend = plots[2].screenshot(return_img=True)
    out = []
    for a in 2 * np.pi * np.arange(frames) / frames:
        shots = []
        for p in plots[:2]:
            p.camera.focal_point, p.camera.up = centre, up
            p.camera.position = centre + dist * (np.cos(a) * z - np.sin(a) * x)
            p.camera.view_angle = 2 * np.degrees(np.arctan(t))
            p.camera.SetWindowCenter(0.14, 0)
            p.reset_camera_clipping_range()
            shots.append((p.screenshot(return_img=True).astype(float), np.nan_to_num(p.get_image_depth(), nan=-1e9)))
        (mol, dm), (srf, ds) = shots
        img = np.where((ds > dm)[..., None], opacity * srf + (1 - opacity) * mol, mol).round().astype(np.uint8)
        out.append(Image.fromarray(np.minimum(img, legend)).resize((width, win[1] // 2), Image.LANCZOS))
    for p in plots:
        p.close()
    sheet = Image.new("RGB", (width, 4 * out[0].height))      # one palette for all frames: no flicker of flat colours
    for k in range(4):
        sheet.paste(out[k * frames // 4], (0, k * out[0].height))
    pal = sheet.quantize(256)
    out = [f.quantize(palette=pal, dither=Image.Dither.FLOYDSTEINBERG) for f in out]
    out[0].save(path, save_all=True, append_images=out[1:], duration=ms, loop=0, optimize=False)
