/* Reads the radio labels: a Code 39 barcode that always holds RA and three digits.
   Because the pattern is known, it is matched as a whole, which still works when the picture is soft. */
const radioBars=(()=>{
  const P={0:'nnnwwnwnn',1:'wnnwnnnnw',2:'nnwwnnnnw',3:'wnwwnnnnn',4:'nnnwwnnnw',5:'wnnwwnnnn',6:'nnwwwnnnn',7:'nnnwnnwnw',8:'wnnwnnwnn',9:'nnwwnnwnn',A:'wnnnnwnnw',R:'wnnnnnwwn','*':'nwnnwnwnn'};
  const Q=4,N=16*Q; /* samples per narrow bar; one letter is 15 wide plus a gap of 1 */
  const erf=x=>{const t=1/(1+.3275911*Math.abs(x)),y=1-((((1.061405429*t-1.453152027)*t+1.421413741)*t-.284496736)*t+.254829592)*t*Math.exp(-x*x);return x<0?-y:y};
  /* one letter, blurred, with the edges of its neighbours (a space before, a gap after) */
  const T={};
  for(const s of[.55,1.05,1.6]){T[s]={};for(const c in P){
    const e=[];let u=0;[...P[c]].forEach((x,i)=>{const w=x==='w'?3:1;if(i%2===0)e.push([u,u+w]);u+=w});
    const a=new Float32Array(N);let m=0,q=0;
    for(let i=0;i<N;i++){const x=(i+.5)/Q-.5;let v=0;for(const[l,r]of e)v+=.5*(erf((r-x)/(s*1.4142))-erf((l-x)/(s*1.4142)));a[i]=v;m+=v/N}
    for(let i=0;i<N;i++){a[i]-=m;q+=a[i]*a[i]}q=Math.sqrt(q);for(let i=0;i<N;i++)a[i]/=q;T[s][c]=a;
  }}
  const S=[.55,1.05,1.6];
  /* find where thin parallel stripes are, and which way they run */
  function stripes(g,w,h){
    const B=Math.max(8,Math.round(w/60)),gw=Math.floor(w/B),gh=Math.floor(h/B),xx=new Float32Array(gw*gh),yy=xx.slice(),xy=xx.slice();
    for(let y=1;y<gh*B-1;y++)for(let x=1;x<gw*B-1;x++){const i=y*w+x,a=g[i+1]-g[i-1],b=g[i+w]-g[i-w],k=(y/B|0)*gw+(x/B|0);xx[k]+=a*a;yy[k]+=b*b;xy[k]+=a*b}
    const out=[];
    for(const[bw,bh]of[[15,4],[24,6],[4,15],[6,24],[9,9]])for(let y=0;y+bh<=gh;y++)for(let x=0;x+bw<=gw;x++){
      let a=0,b=0,c=0,low=1e9;for(let j=y;j<y+bh;j++)for(let i=x;i<x+bw;i++){const k=j*gw+i;a+=xx[k];b+=yy[k];c+=xy[k]}
      const d=Math.hypot(a-b,2*c);out.push([d*(d/(a+b+1))**2/Math.sqrt(bw*bh),(x+bw/2)*B,(y+bh/2)*B,.5*Math.atan2(2*c,a-b)]);
    }
    out.sort((p,q)=>q[0]-p[0]);const keep=[];
    for(const o of out){if(keep.every(k=>Math.hypot(k[1]-o[1],k[2]-o[2])>B*4||Math.abs(Math.sin(k[3]-o[3]))>.1))keep.push(o);if(keep.length>=4)break}
    return keep;
  }
  /* brightness along a line across the stripes, averaged a little along them */
  function line(g,w,h,cx,cy,a,off,half,lean){
    const dx=Math.cos(a),dy=Math.sin(a),lx=Math.cos(a+lean),ly=Math.sin(a+lean),R=Math.ceil(Math.hypot(w,h)/2),o=new Float32Array(2*R+1);let lo=-1,hi=-1;
    for(let i=-R;i<=R;i++){let v=0,n=0;for(let j=-half;j<=half;j+=2){const x=cx+i*lx-(off+j)*dy,y=cy+i*ly+(off+j)*dx,xi=x|0,yi=y|0;if(xi<0||yi<0||xi>=w-1||yi>=h-1)continue;const fx=x-xi,fy=y-yi,k=yi*w+xi;v+=(g[k]*(1-fx)+g[k+1]*fx)*(1-fy)+(g[k+w]*(1-fx)+g[k+w+1]*fx)*fy;n++}
      if(n){o[i+R]=255-v/n;if(lo<0)lo=i+R;hi=i+R}}
    return lo<0||hi-lo<80?null:o.slice(lo,hi+1);
  }
  const buf=new Float32Array(N);
  /* how well one letter fits when it starts at x, with narrow bars m wide */
  function fit(p,x,m,t){
    let s=0,q=0,c=0;const st=m/Q;let u=x-m*.5+st*.5;if(u<0||u+st*N>=p.length-1)return-1;
    for(let i=0;i<N;i++,u+=st){const k=u|0,f=u-k,v=p[k]*(1-f)+p[k+1]*f;buf[i]=v;s+=v}s/=N;
    for(let i=0;i<N;i++){const v=buf[i]-s;q+=v*v;c+=v*t[i]}
    return q<N*4?0:c/Math.sqrt(q);
  }
  const FIX=[[0,'*'],[1,'R'],[2,'A'],[6,'*']],DIG='0123456789';
  /* where letter i starts and how wide its bars are, when x is the middle of the barcode and k is how far the label leans away */
  function place(x,m,k,i){const U=i*16-48,d=1-k*U/55.5,q=m/(d*d);return[x+m*U/d-7.5*q,q]}
  function solve(p,x0,m,c,s,full){
    const at=i=>place(x0,m,c,i);
    const best=(i,l)=>{const[x,mm]=at(i);let b=-1;for(const d of[-.7,-.35,0,.35,.7])b=Math.max(b,fit(p,x+d*mm,mm,T[s][l]));return b};
    /* labels wear at the ends: a scratched first or last star may be ignored, if the rest fits well */
    const v=FIX.map(([i,l])=>best(i,l)),star=Math.min(v[0],v[3]),good=Math.max(v[0],v[3]);let f=v[1]+v[2]+good,low=Math.min(v[1],v[2],good),n=3;
    if(!full){if(star>.6){f+=star;n++}else f-=.05*(1-star);return{f:f/n,star,low,best}}
    let gap=9,t='';for(let i=3;i<6;i++){let a=-1,b=-1,z='';for(const d of DIG){const q=best(i,d);if(q>a){b=a;a=q;z=d}else if(q>b)b=q}t+=z;f+=a;n++;low=Math.min(low,a);gap=Math.min(gap,a-b)}
    if(star>.6){f+=star;n++}
    return{f:f/n,star,low,gap,t,best};
  }
  /* tilts: how much the label may lean away from the camera (0 = facing it) */
  return function(g,w,h,tilts=[[0,0],[.13,0],[-.13,0],[.065,0],[-.065,0],[0,.08],[0,-.08]]){
    let top=null;const where=stripes(g,w,h);
    for(const[c0,lean]of tilts)for(const[,cx,cy,a0]of where)for(const flip of[0,Math.PI]){
      const a=a0+flip;
      for(const off of[0,-w*.03,w*.03]){
        const p=line(g,w,h,cx,cy,a,off,Math.max(3,w/110|0),lean);if(!p)continue;
        const cand=[];
        for(let m=Math.max(1.5,p.length*.2/111);m*100<p.length;m*=1.012){
          for(let x=m*44;x+m*44<p.length;x+=m*.5){
            const t=T[1.05],P1=i=>{const[a,q]=place(x,m,c0,i);return fit(p,a,q,t[i===1?'R':i===2?'A':'*'])},r=P1(1);if(r<.35)continue;const q=P1(2);if(q<.3)continue;
            const y=P1(0),e=P1(6);if(Math.max(y,e)<.35)continue;
            const v=r+q+Math.max(y,e)+.6*Math.max(0,Math.min(y,e));if(v>1.6)cand.push([v,x,m]);
          }
        }
        cand.sort((q,r)=>r[0]-q[0]);
        /* keep different places, not the same one five times */
        const pick=[];for(const q of cand){if(pick.every(k=>Math.abs(k[1]-q[1])>q[2]*2||Math.abs(k[2]/q[2]-1)>.03))pick.push(q);if(pick.length>=6)break}
        for(const[,x1,m1]of pick){
          const climb=(b,full,from)=>{let{x,m,c,s,f}=b;
            for(let st=from;st>.1;st*=.5){let go=true,it=0;while(go&&it++<6){go=false;for(const[dx,dm,dc]of[[.5,0,0],[-.5,0,0],[0,.008,0],[0,-.008,0],[0,0,.012],[0,0,-.012],[.3,0,.012],[-.3,0,-.012]]){const X=x+dx*st*m,M=m*(1+dm*st),C=Math.max(-.2,Math.min(.2,c+dc*st)),v=solve(p,X,M,C,s,full).f;if(v>f+1e-4){f=v;x=X;m=M;c=C;go=true}}}}
            return{x,m,c,s,f}};
          let b=null;for(const s of S){const q=climb({x:x1,m:m1,c:c0,s,f:solve(p,x1,m1,c0,s).f},false,1);if(!b||q.f>b.f)b=q}
          if(b.f<.7)continue;
          b=climb({...b,f:solve(p,b.x,b.m,b.c,b.s,true).f},true,1);
          const r=solve(p,b.x,b.m,b.c,b.s,true),worn=r.star<.82,o={v:'RA'+r.t,fit:r.f,low:worn?r.low-.03:Math.min(r.low,r.star),gap:worn?r.gap-.02:r.gap,worn,c0,lean,c:b.c,blur:b.s,m:b.m};o.score=o.fit*.5+o.low*.5+Math.min(.25,Math.max(0,o.gap));
          if(!top||o.score>top.score)top=o;
        }
        if(top&&top.low>.85&&top.gap>.12)return top;
      }
    }
    return top;
  };
})();
if(typeof module!=='undefined')module.exports=radioBars;
if(typeof importScripts==='function')onmessage=e=>{const{id,g,w,h,tilts}=e.data;let r=null;try{r=radioBars(g,w,h,tilts||undefined)}catch(_){}postMessage({id,r})};
