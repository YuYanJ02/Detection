// Both renderers consume the same positions. Leave the job and its J2000 summary intact.
function orbitSceneData(job, frame) {
  if (frame !== "MCEMR") return {...job,frame};
  const transform = item => {
    if (!item.mcemr) return {...item,orbit:null};
    const {orbit} = item.mcemr;
    return {...item,...item.mcemr,initial_pos:[orbit.x[0],orbit.y[0],orbit.z[0]]};
  };
  const observer = transform(job.observer);
  const targets = (job.targets || []).map(transform);
  // Avoid compressing a purely lunar view just to fit a distant Earth.
  const showEarth = [observer,...targets].some(t =>
    t.orbit?.x.some(x => x < observer.earth_x * 0.5));
  return {...job,frame,observer,targets,showEarth};
}
function makeOrbitView(canvas) {
  const c = canvas.getContext("2d");
  let data, selection, width, height, angle, elevation, zoom, offset, scheduled;
  let stars = [], anchor = null, revision;
  const rad = Math.PI / 180;
  const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const clamp = (x,a,b) => Math.min(b,Math.max(a,x));
  const norm = a => Math.hypot(...a);
  function reset() {
    anchor = null;
    angle = data?.frame==="MCEMR" ? 12 : 114; elevation = canvas.clientWidth < 500 ? 49 : 29;
    zoom = 1; offset = [0,0];
    request();
  }
  function request() {
    if (!scheduled) scheduled = requestAnimationFrame(draw);
  }
  function resize() {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    width = canvas.clientWidth; height = canvas.clientHeight;
    if (!width || !height) return;
    canvas.width = Math.round(width*dpr); canvas.height = Math.round(height*dpr);
    c.setTransform(dpr,0,0,dpr,0,0);
    let seed = 53;
    const random = () => ((seed = (Math.imul(seed,1664525)+1013904223)>>>0)/4294967296);
    stars = Array.from({length:Math.ceil(width*height/670)},()=>[random()*width,random()*height,random()**4]);
    request();
  }
  function dotAt(x,y,r,fill) {
    c.fillStyle=fill;c.beginPath();c.arc(x,y,r,0,2*Math.PI);c.fill();
  }
  function line(points, color, size=1, dash=[]) {
    c.lineWidth=size;c.strokeStyle=color;c.setLineDash(dash);c.beginPath();
    let pen=false;
    for (const p of points) {
      if (!p) {pen=false;continue;}
      if (pen) c.lineTo(p[0],p[1]); else c.moveTo(p[0],p[1]);
      pen=true;
    }
    c.stroke();c.setLineDash([]);
  }
  function background() {
    const bg=c.createRadialGradient(width*.5,height*.52,0,width*.5,height*.52,width*.67);
    bg.addColorStop(0,"#142e54");bg.addColorStop(.56,"#0b1a34");bg.addColorStop(1,"#060e1f");
    c.fillStyle=bg;c.fillRect(0,0,width,height);
    for(const [x,y,s] of stars) dotAt(x,y,.35+.65*s,"rgba(195,224,255,"+(.17+.56*s)+")");
  }
  // Compute the terminator from the supplied Sun vector. Graticule is schematic.
  function sphereBody(x,y,r,sun,axes,lunar) {
    if (x+r<0||x-r>width||y+r<0||y-r>height) return;
    const light=sun && norm(sun)>0 ? axes.map(a=>dot(a,sun)/norm(sun)) : [0,0,0];
    c.save();
    c.shadowColor=lunar?"#c8d0dc":"#3d9eff";c.shadowBlur=16;
    dotAt(x,y,r,"#214873");c.shadowBlur=0;
    const n=clamp(Math.round(4*r),48,420);
    const sphere=document.createElement("canvas");sphere.width=n;sphere.height=n;
    const buffer=sphere.getContext("2d"),pixels=buffer.createImageData(n,n);
    for(let j=0;j<n;j++)for(let i=0;i<n;i++){
      const a=2*(i+.5)/n-1,b=2*(j+.5)/n-1,z=Math.sqrt(1-a*a-b*b);
      if(!Number.isFinite(z))continue;
      const d=a*light[0]+b*light[1]+z*light[2],k=4*(j*n+i);
      const day=Math.pow(Math.max(0,d),.64),rim=(1-z)**3;
      const stripe=.92+.08*Math.sin(30*b+Math.sin(7*a)*2+2*z);
      pixels.data[k]=5+day*42+rim*105;
      pixels.data[k+1]=20+day*113*stripe+rim*147;
      pixels.data[k+2]=53+day*183*stripe+rim*185;
      if(lunar){
        const shade=64+day*172+rim*31;
        pixels.data[k]=shade-6;pixels.data[k+1]=shade;pixels.data[k+2]=shade+9;
      }
      pixels.data[k+3]=255;
    }
    buffer.putImageData(pixels,0,0);c.drawImage(sphere,x-r,y-r,2*r,2*r);
    c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.strokeStyle="#9edfff9c";c.lineWidth=1;c.stroke();
    c.clip();
    if(!lunar && r>8){
      for(let j=-3;j<=3;j++){
        c.beginPath();c.ellipse(x,y,Math.max(.1,r*Math.abs(Math.sin(.44*j))),r,-.18,0,2*Math.PI);
        c.strokeStyle="#c9eaff32";c.lineWidth=.6;c.stroke();
        c.beginPath();c.ellipse(x,y+j*r*.29,r,.23*r,-.18,0,Math.PI);c.stroke();
      }
    }
    c.restore();
  }
  function draw() {
    scheduled=0;
    if (!width || !height || canvas.hidden) return;
    background();
    if(!data?.observer?.orbit) {
      c.font="14px Microsoft YaHei";c.textAlign="center";c.fillStyle="#b8cde6";
      c.fillText("等待观测轨道数据",width/2,height/2);return;
    }
    const a=angle*rad,b=elevation*rad,ca=Math.cos(a),sa=Math.sin(a),cb=Math.cos(b),sb=Math.sin(b);
    const axes=[[ca,sa,0],[sa*sb,-ca*sb,-cb],[sa*cb,-ca*cb,sb]];
    const roll=-.17, cr=Math.cos(roll),sr=Math.sin(roll);
    for(let j=0;j<3;j++){
      const u=axes[0][j],v=axes[1][j];
      axes[0][j]=cr*u-sr*v;axes[1][j]=sr*u+cr*v;
    }
    const tracks = (data.targets||[]).filter(t=>t.orbit && t.status==="done")
      .map(t=>({source:t,selected:t.index===selection,other:t.index!==selection}))
      .sort((a,b)=>Number(b.other)-Number(a.other));
    tracks.push({source:data.observer,observer:true});
    const lunar=data.frame==="MCEMR";
    const bodies=[{x:0,r:lunar?1737.4:6371,lunar,sun:data.observer.sun_dir}];
    if(data.showEarth)bodies.push({x:data.observer.earth_x,r:6371,sun:data.observer.earth_sun_dir});
    let minX=Infinity,maxX=-Infinity,minY=Infinity,maxY=-Infinity;
    for(const body of bodies){
      const [u,v,z]=axes.map(a=>a[0]*body.x);
      body.depth=z;
      minX=Math.min(minX,u-body.r);maxX=Math.max(maxX,u+body.r);
      minY=Math.min(minY,v-body.r);maxY=Math.max(maxY,v+body.r);
    }
    for (const t of tracks) {
      const {x,y,z}=t.source.orbit;
      t.points=x.map((_,i)=>{
        const p=[x[i],y[i],z[i]],u=dot(axes[0],p),v=dot(axes[1],p);
        minX=Math.min(minX,u);maxX=Math.max(maxX,u);minY=Math.min(minY,v);maxY=Math.max(maxY,v);
        return [u,v,dot(axes[2],p)];
      });
    }
    const ratio=Math.min(Math.max(1,width-(width<440?48:90))/(maxX-minX),Math.max(1,height-123)/(maxY-minY));
    if (!anchor) anchor={ratio,center:axes[0].map((x,j)=>
      x*(minX+maxX)/2+axes[1][j]*(minY+maxY)/2)};
    const scale=anchor.ratio*zoom;
    const cx=width/2+offset[0]-dot(axes[0],anchor.center)*scale;
    const cy=height/2+7+offset[1]-dot(axes[1],anchor.center)*scale;

    function project(p){return [cx+dot(axes[0],p)*scale,cy+dot(axes[1],p)*scale]}
    const unit=10**Math.floor(Math.log10(125/scale));
    const step=[5,2,1].find(n=>n*unit*scale<=125)*unit;
    const radius=Math.ceil(Math.max(width,height)/scale/step)*step;
    for(let d=step;d<=radius;d+=step){
      line(Array.from({length:161},(_,i)=>project([d*Math.cos(i*Math.PI/80),d*Math.sin(i*Math.PI/80),0])),"#7299cf27",.85,[3,5]);
    }
    for(let j=0;j<12;j++)line([[cx,cy],project([radius*Math.cos(j*Math.PI/6),radius*Math.sin(j*Math.PI/6),0])],"#799ad51c",.8);
    for (const t of tracks) {
      t.path=t.points.map(p=>[cx+p[0]*scale,cy+p[1]*scale,p[2]]);
      t.color=t.observer?"#4edaff":t.other?"#9bafd1":"#ffb069";
      t.size=t.other?1.1:2.3;
      if(!t.other){c.shadowColor=t.color;c.shadowBlur=7;}
      line(t.path,t.color,t.size);c.shadowBlur=0;
    }
    for(const body of bodies.sort((a,b)=>a.depth-b.depth)){
      const [x,y]=project([body.x,0,0]), r=Math.max(body.lunar?4:3,body.r*scale);
      Object.assign(body,{px:x,py:y,radius:r});
      sphereBody(x,y,r,body.sun,axes,body.lunar);
      c.save();c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.clip();
      for(const t of tracks)line(t.path.map(p=>p[2]<body.depth?null:p),t.color,t.size);
      c.restore();
      if(lunar){
        c.font="12px Microsoft YaHei";c.textAlign="center";c.fillStyle="#cfddf1";
        c.fillText(body.lunar?"月球":"地球 · 中点",x,y+r+16);
      }
    }
    const labels=[];
    for(const t of tracks) {
      const first=t.path[0];if(!first)continue;
      const [x,y,z]=first;
      if(bodies.some(b=>z<b.depth && Math.hypot(x-b.px,y-b.py)<b.radius))continue;
      const r=t.other?3:4.6;
      dotAt(x,y,r+5,t.color+"30");dotAt(x,y,r+1.4,"#061429");dotAt(x,y,r,t.color);
      if(t.other)continue;
      dotAt(x,y,1.8,"white");
      if(width<440)continue;
      const name=t.observer?"观测卫星":"目标 "+String(t.source.index).padStart(2,"0");
      const flip=x>width*.69,side=flip?-1:1;
      let ty=clamp(y-17,69,height-56);
      if(labels.some(l=>Math.abs(x-l[0])<100 && Math.abs(ty-l[1])<24))ty+=30;
      const tx=x+side*21;
      line([[x+side*5,y-3],[tx,ty],[tx+side*5,ty]],t.color+"b0");
      c.font="500 12px Microsoft YaHei";c.textAlign=flip?"right":"left";
      c.lineWidth=4;c.strokeStyle="#0c1a31";c.strokeText(name,tx+side*9,ty+4);c.fillStyle=t.color;c.fillText(name,tx+side*9,ty+4);
      labels.push([x,ty]);
    }
    const origin=[width-52,height-84];
    for(let j=0;j<3;j++){
      const x=axes[0][j],y=axes[1][j],color=["#ff9786","#62e5bb","#80b9ff"][j];
      if(Math.hypot(x,y)<.13)continue;
      line([origin,[origin[0]+22*x,origin[1]+22*y]],color,1.55);
      c.font="11px Consolas";c.textAlign="center";c.fillStyle=color;
      c.fillText("XYZ"[j],origin[0]+32*x,origin[1]+32*y+4);
    }
  }
  let drag;
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY]};
  canvas.onlostpointercapture=()=>{drag=null};
  canvas.onpointermove=e=>{
    if(!drag)return;
    const x=e.clientX-drag[0],y=e.clientY-drag[1];
    drag=[e.clientX,e.clientY];
    if(e.shiftKey||e.buttons===2){offset[0]+=x;offset[1]+=y;}
    else{angle-=x*.4;elevation=clamp(elevation+y*.4,-90,90);}
    request();
  };
  canvas.oncontextmenu=e=>e.preventDefault();
  canvas.onwheel=e=>{
    if(!anchor)return;e.preventDefault();
    const rect=canvas.getBoundingClientRect(),x=e.clientX-rect.left-width/2,y=e.clientY-rect.top-height/2-7;
    const prev=zoom;zoom=clamp(zoom*Math.exp(-.0014*e.deltaY),.25,45);
    offset=[x-(x-offset[0])*zoom/prev,y-(y-offset[1])*zoom/prev];request();
  };
  canvas.ondblclick=reset;
  new ResizeObserver(()=>{anchor=null;resize()}).observe(canvas);
  reset();
  return {reset,update(job,id){
    const key=job?.job_id||job?.id||job?.preview||null;
    const changed=key!==revision || data?.frame!==job?.frame || data?.showEarth!==job?.showEarth;
    revision=key;
    if(data?.targets?.length!==job?.targets?.length)anchor=null;
    data=job;selection=id;if(changed)reset();else request();
  }};
}
