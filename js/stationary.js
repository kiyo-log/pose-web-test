/* 静止球専用。画面座標はこのモジュール内では解析画像のピクセル。
 * 円周の勾配で候補を作り、内側の模様が動く境界と、
 * そこから離れる物体、同時刻の足の接近を別々に確認する。 */
const rays = Array.from({length: 32}, (_,i) =>
  [Math.cos(i * Math.PI / 16), Math.sin(i * Math.PI / 16)]);
const distance = (a,b) => Math.hypot(a.x-b.x,a.y-b.y);
const median = a => a.slice().sort((a,b)=>a-b)[Math.floor(a.length/2)];

function ring(f,x,y,r) {
  const {w,h,gray:g} = f;
  if (x < r+2 || y < r+2 || x >= w-r-2 || y >= h-r-2) return 0;
  let strength=0, sectors=0;
  for(let i=0;i<rays.length;i++){
    const [dx,dy]=rays[i];
    const at=k=>g[Math.round(y+dy*k)*w+Math.round(x+dx*k)];
    const edge=Math.abs(at(r-1.15)-at(r+1.15));
    if(edge>21) sectors |= 1<<(i>>2);
    strength+=Math.min(1,edge/55);
  }
  let n=0;
  for(;sectors;sectors>>=1)n+=sectors&1;
  return n>=6 ? strength/rays.length : 0;
}

// Both polarities vote, so a dark ball can win on a light surface.
function circles(f) {
  const {gray:g,w,h}=f, edges=[], votes=new Uint16Array(w*h);
  for(let y=Math.floor(h*.3); y<h-1;y++)for(let x=1;x<w-1;x++){
    const i=y*w+x,dx=g[i+1]-g[i-1],dy=g[i+w]-g[i-w],len=Math.hypot(dx,dy);
    if(len>=32)edges.push([x,y,dx/len,dy/len]);
  }
  const hits=[];
  for(let r=Math.max(4,Math.round(.014*w));r<=Math.min(w*.09,h*.19);r++){
    votes.fill(0);
    for(const [x,y,u,v] of edges){
      const k=Math.round(y+v*r)*w+Math.round(x+u*r);
      const l=Math.round(y-v*r)*w+Math.round(x-u*r);
      if(k>=0&&k<votes.length)votes[k]++;
      if(l>=0&&l<votes.length)votes[l]++;
    }
    for(let y=Math.floor(h*.32);y<h-r-2;y++)for(let x=r+2;x<w-r-2;x++){
      const i=y*w+x;
      if(votes[i]<2) continue;
      let sum=0;
      for(let j=i-w;j<=i+w;j+=w)sum+=votes[j-1]+votes[j]+votes[j+1];
      if(sum<Math.max(9,r*1.35))continue;
      const score=ring(f,x,y,r);
      if(score>.43)hits.push({x,y,r,score,rank:score*Math.sqrt(Math.min(45,sum)*r)});
    }
  }
  const out=[];
  for(const c of hits.sort((a,b)=>b.rank-a.rank)){
    if(!out.some(p=>distance(c,p)<Math.max(c.r,p.r)*1.15))out.push(c);
    if(out.length===10)break;
  }
  return out;
}

function disk(r) {
  const pts=[];
  for(let y=-r;y<=r;y++)for(let x=-r;x<=r;x++)
    if(x*x+y*y<=r*r*.54)pts.push([x,y]);
  return pts;
}
function change(a,b,c,pts) {
  let n=0;
  for(const [x,y] of pts){
    const k=(c.y+y)*a.w+c.x+x;
    n+=Math.min(90,Math.abs(a.gray[k]-b.gray[k]));
  }
  return n/pts.length;
}

// Require approach by one and the same toe in a short interval around departure.
function contact(track,c,t,w,h){
  const choices=[];
  for(const side of ['left','right']){
    const near=[],before=[],after=[],origins=[];
    for(const p of track){
      const f=p[side],dt=p.t-t;
      if(!f||f.vis<.15||dt<-.34||dt>.19)continue;
      const d=Math.hypot(f.x*w-c.x,f.y*h-c.y)/c.r;
      if(Math.abs(dt)<=.092)near.push({d,t:p.t});
      if(dt<-.115){ before.push(d); origins.push({x:f.x*w,y:f.y*h}); }
      if(dt>.06)after.push(d);
    }
    if(!near.length||!before.length)continue;
    const best=near.sort((a,b)=>a.d-b.d)[0], approach=median(before)-best.d;
    if(best.d>2.15 || (approach<.45 && !(after.length && median(after)>best.d+.8 && approach>.03)))continue;
    choices.push({side,t:best.t,dist:best.d*c.r/w,approach,origin:origins.at(-1)});
  }
  return choices.sort((a,b)=>b.approach-a.approach)[0];
}

// In the outgoing corridor, require new pixels with the original ball's contrast.
// Reject a single flash, a moving shadow, and a path that doubles back.
function departure(frames,i,c,pts,components){
  const pre=frames[i-1],{w,h,gray}=pre, {x,y,r}=c;
  const tones=pts.map(([dx,dy])=>gray[(y+dy)*w+x+dx]).sort((a,b)=>a-b);
  const bg=median(rays.map(([u,v])=>gray[Math.round(y+v*(r+2))*w+Math.round(x+u*(r+2))]));
  const lo=tones[Math.floor(tones.length*.15)],hi=tones[Math.floor(tones.length*.85)];
  const sign=median(tones)>=bg?1:-1;
  const target=sign>0?hi:lo;
  if(!Number.isFinite(bg) || sign*(target-bg)<24)return null;
  const paths=[];
  for(let j=i;j<Math.min(frames.length,i+12);j++){
    const f=frames[j],dt=f.t-frames[i].t;
    if(dt>.42)break;
    const mask=new Uint8Array(w*h);
    for(let k=0;k<mask.length;k++){
      const v=f.gray[k];
      if(sign*(v-gray[k])>23 && sign*(v-bg)>.46*sign*(target-bg))mask[k]=1;
    }
    const next=[];
    for(const comp of components(mask,w,h)){
      const p={x:comp.cx*w,y:comp.cy*h,t:f.t};
      const a=comp.n/(Math.PI*r*r),size=Math.max(comp.bw*w,comp.bh*h)/r;
      const d=distance(p,c)/r;
      if(a<.18||a>1.85||size<.88||size>4.2||d<1.05)continue;
      if(dt<=.14 && d<3+dt*58)next.push([p]);
      for(const tr of paths){
        const q=tr[tr.length-1],gap=p.t-q.t;
        if(gap<=0||gap>.145||d<distance(q,c)/r+.23)continue;
        const v=distance(p,q)/gap;
        const u=distance(q,c)/(q.t-pre.t);
        const along=((p.x-q.x)*(q.x-x)+(p.y-q.y)*(q.y-y))/(distance(p,q)*distance(q,c));
        if(v>4*w||along<.82||v<u*.28||v>u*3.5)continue;
        const t2=[...tr,p];
        if(t2.length>=3 && d>3.4)return t2;
        next.push(t2);
      }
    }
    paths.push(...next.slice(0,60));
  }
  return null;
}

export function stationaryBall(frames,track,components,trace) {
  if(!track?.length||frames.length<7)return null;
  const {w,h}=frames[0],results=[];
  let next=-Infinity;
  for(let a=0;a<frames.length-6;a++){
    const seed=frames[a];
    if(seed.t<next)continue;
    next=seed.t+.22;
    const nearby=track.filter(p=>p.t>=seed.t && p.t<=seed.t+.72);
    if(!nearby.length)continue;
    for(const c of circles(seed)){
      if(!nearby.some(p=>['left','right'].some(s=>p[s] && Math.hypot(p[s].x*w-c.x,p[s].y*h-c.y)<4*c.r)))continue;
      const pts=disk(c.r);
      for(let i=a+1;i<frames.length-3;i++){
        const f=frames[i],prev=frames[i-1],dur=f.t-seed.t;
        if(dur>.63||f.t-prev.t>.14)break;
        if(change(prev,f,c,pts)<13)continue;
        if(i-a<3||dur<.185||change(seed,prev,c,pts)>14||ring(prev,c.x,c.y,c.r)<.32)break;
        const anchor=contact(track,c,(f.t+prev.t)/2,w,h);
        if(!anchor)break;
        const post=frames.slice(i+1).filter(p=>p.t>=f.t+.1&&p.t<=f.t+.37);
        if(post.length<2||median(post.map(p=>change(prev,p,c,pts)))<26)break;
        const path=departure(frames,i,c,pts,components);
        trace?.({c,t:f.t,anchor,path});
        if(path){
          const end=path.at(-1),origin=anchor.origin;
          const alignment=((c.x-origin.x)*(end.x-c.x)+(c.y-origin.y)*(end.y-c.y))/(distance(c,origin)*distance(c,end)||1);
          if(alignment<.25 || path[0].t-f.t>.11)break;
          const strength=(c.score+ring(prev,c.x,c.y,c.r))/2;
          results.push({x:(c.x+.5)/w,y:(c.y+.5)/h,r:c.r/w,source:'foot',
            tMotion:f.t,tImpactFrame:prev.t,tContact:(prev.t+f.t)/2,tImpact:(prev.t+f.t)/2,
            confidence:Math.round((.5+.45*strength)*100)/100,trackFrames:path.length+1,
            verified:true,footAnchor:anchor,ballSpeedMs:null,departure:path, scanWidth:w});
        }
        break;
      }
    }
  }
  results.sort((a,b)=>b.confidence-a.confidence);
  const best=results[0];
  if(!best||results.some(p=>Math.abs(p.tMotion-best.tMotion)>.13 ||
    Math.hypot((p.x-best.x)*w,(p.y-best.y)*h)>best.r*w))return null;
  return best;
}

// Refine only the small neighbourhood around the verified coarse event.
// read(t, crop) returns pixels and the actual presentation time, not the seek request.
export async function refineBoundary(m, width, height, fps, read) {
  if(!m?.verified)return null;
  const dt=1/Math.min(120,Math.max(15,fps||30));
  const size=Math.min(width,height,Math.max(36,Math.round(4*m.r*width)));
  const crop={x:Math.round(m.x*width-size/2),y:Math.round(m.y*height-size/2),size,out:96};
  if(crop.x<0||crop.y<0||crop.x+size>width||crop.y+size>height)return null;
  const frames=[];
  const start=Math.max(0,Math.floor((m.tImpactFrame-.105)/dt));
  const end=Math.ceil((m.tMotion+.085)/dt);
  for(let k=start;k<=end;k++){
    const f=await read(k*dt,crop);
    if(f && Number.isFinite(f.t) && Math.abs(f.t-k*dt)<=dt*1.25 &&
      (!frames.length||f.t-frames.at(-1).t>dt*.36))frames.push(f);
  }
  if(frames.length<4)return null;
  const first=frames[0],base=frames[1];
  let best=null;
  // Maximise persistent edge coverage, preferring the expected apparent size.
  for(let r=17;r<=31;r++)for(let y=38;y<=57;y++)for(let x=38;x<=57;x++){
    const score=(ring(first,x,y,r)+ring(base,x,y,r))*.5-.005*Math.abs(r-24);
    if(!best||score>best.score)best={x,y,r,score};
  }
  const c=best.score>=.28?best:{x:47,y:47,r:24};
  const pts=disk(c.r);
  const noise=change(first,base,c,pts);
  if(noise>12)return null;
  for(let i=2;i<frames.length-1;i++){
    const prev=frames[i-1],f=frames[i];
    if(change(prev,f,c,pts)<Math.max(13,noise*3))continue;
    if(f.t-prev.t>dt*1.65 || Math.abs(f.t-m.tMotion)>.12 ||
       change(base,prev,c,pts)>18 || change(prev,frames[i+1],c,pts)<22)return null;
    const time=(prev.t+f.t)*.5;
    // Estimate in playback seconds. app.js converts once before combining.
    const diameter=2*c.r*size/96/width*m.scanWidth;
    const [a,b,last]=m.departure;
    const speed1=distance(a,b)/(b.t-a.t),speed2=distance(b,last)/(last.t-b.t);
    const drift=Math.abs(speed1-speed2)/Math.max(speed1,speed2);
    const velocity=distance(a,last)/(last.t-a.t);
    const ballSpeedMs=drift<.28 && best.score>=.28 ? velocity*.22/diameter : null;
    return {...m,x:(crop.x+(c.x+.5)*size/96)/width,y:(crop.y+(c.y+.5)*size/96)/height,
      r:c.r*size/96/width,tImpactFrame:prev.t,tMotion:f.t,tContact:time,tImpact:time,refined:true,ballSpeedMs,depthSuspected:drift>.18};
  }
  return null;
}
