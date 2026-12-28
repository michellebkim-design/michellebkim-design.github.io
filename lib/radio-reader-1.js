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
  function line(g,w,h,cx,cy,a,off,half){
    const dx=Math.cos(a),dy=Math.sin(a),R=Math.ceil(Math.hypot(w,h)/2),o=new Float32Array(2*R+1);let lo=-1,hi=-1;
    for(let i=-R;i<=R;i++){let v=0,n=0;for(let j=-half;j<=half;j+=2){const x=cx+i*dx-(off+j)*dy,y=cy+i*dy+(off+j)*dx,xi=x|0,yi=y|0;if(xi<0||yi<0||xi>=w-1||yi>=h-1)continue;const fx=x-xi,fy=y-yi,k=yi*w+xi;v+=(g[k]*(1-fx)+g[k+1]*fx)*(1-fy)+(g[k+w]*(1-fx)+g[k+w+1]*fx)*fy;n++}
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
  function solve(p,x0,m,c,s){
    /* c: the label may curve or tilt away, so letters may get slowly narrower */
    const at=i=>{const u=i*16-48;return[x0+m*(i*16)+c*m*u*u/48,m*(1+2*c*(u+7.5)/48)]};
    const best=(i,l)=>{const[x,mm]=at(i);let b=-1;for(const d of[-.7,-.35,0,.35,.7])b=Math.max(b,fit(p,x+d*mm,mm,T[s][l]));return b};
    let f=0,low=1;for(const[i,l]of FIX){const v=best(i,l);f+=v;low=Math.min(low,v)}
    return{f:f/4,low,best};
  }
  return function(g,w,h){
    let top=null;
    for(const[,cx,cy,a0]of stripes(g,w,h))for(const flip of[0,Math.PI]){
      const a=a0+flip;
      for(const off of[0,-w*.03,w*.03]){
        const p=line(g,w,h,cx,cy,a,off,Math.max(3,w/110|0));if(!p)continue;
        const cand=[];
        for(let m=Math.max(1.6,p.length*.2/111);m*111<p.length;m*=1.012){
          for(let x=0;x+m*111<p.length;x+=m*.5){
            const t=T[1.05];let v=fit(p,x,m,t['*']);if(v<.3)continue;
            const e=fit(p,x+96*m,m,t['*']);if(e<.2||v+e<.8)continue;
            v+=e+fit(p,x+16*m,m,t.R)+fit(p,x+32*m,m,t.A);if(v>1.9)cand.push([v,x,m]);
          }
        }
        cand.sort((q,r)=>r[0]-q[0]);
        for(const[,x1,m1]of cand.slice(0,5)){
          let b=null;
          for(const s of S){let x=x1,m=m1,c=0,cur=solve(p,x,m,c,s).f;
            for(let st=1;st>.1;st*=.5){let go=true,it=0;while(go&&it++<6){go=false;for(const[dx,dm,dc]of[[.5,0,0],[-.5,0,0],[-.4,.008,0],[.4,-.008,0],[0,.008,0],[0,-.008,0],[0,0,.02],[0,0,-.02]]){const X=x+dx*st*m,M=m*(1+dm*st),C=Math.max(-.12,Math.min(.12,c+dc*st)),v=solve(p,X,M,C,s).f;if(v>cur+1e-4){cur=v;x=X;m=M;c=C;go=true}}}}
            if(!b||cur>b.f)b={f:cur,x,m,c,s};
          }
          const r=solve(p,b.x,b.m,b.c,b.s);let v='',gap=9,dl=1;
          for(let i=3;i<6;i++){const z=[...DIG].map(d=>[r.best(i,d),d]).sort((q,k)=>k[0]-q[0]);v+=z[0][1];gap=Math.min(gap,z[0][0]-z[1][0]);dl=Math.min(dl,z[0][0])}
          const o={v:'RA'+v,fit:r.f,low:Math.min(r.low,dl),gap,blur:b.s,m:b.m};o.score=o.fit*.5+o.low*.5+Math.min(.25,gap);
          if(!top||o.score>top.score)top=o;
        }
        if(top&&top.low>.85&&top.gap>.12)return top;
      }
    }
    return top;
  };
})();
if(typeof module!=='undefined')module.exports=radioBars;
if(typeof importScripts==='function')onmessage=e=>{const{id,g,w,h}=e.data;let r=null;try{r=radioBars(g,w,h)}catch(_){}postMessage({id,r})};
