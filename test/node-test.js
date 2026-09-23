const STX = require('../src/core.js');
function rnd(n){const a=new Uint8Array(n);for(let i=0;i<n;i++)a[i]=Math.random()*256|0;return a;}
// RS round trip
for (const nsym of [16,32,48,64]) {
  let ok=0;
  for (let t=0;t<200;t++){
    const k=255-nsym, m=rnd(k), cw=STX.rsEncode(m,nsym);
    const ne=Math.floor(Math.random()*(nsym/2+1));
    const pos=new Set(); while(pos.size<ne) pos.add(Math.random()*255|0);
    for(const p of pos) cw[p]^=1+(Math.random()*255|0);
    const d=STX.rsDecode(cw,nsym);
    if (d.every((v,i)=>v===m[i]) && d.nerr===ne) ok++;
  }
  console.log('RS nsym',nsym,'ok',ok,'/200');
}
// render + decode
function render(grid, cols, rows, cell, W, H, ox, oy, noise){
  const img={width:W,height:H,data:new Uint8ClampedArray(W*H*4)};
  for(let i=0;i<W*H;i++){const v=(Math.random()*255)|0;img.data[i*4]=v;img.data[i*4+1]=(v*7)&255;img.data[i*4+2]=v;img.data[i*4+3]=255;}
  const Q=STX.QUIET, cw=(cols+2*Q)*cell, ch=(rows+2*Q)*cell;
  for(let y=0;y<ch;y++)for(let x=0;x<cw;x++){
    const c=Math.floor(x/cell)-Q, r=Math.floor(y/cell)-Q;
    let v=255; if(c>=0&&r>=0&&c<cols&&r<rows&&grid[r*cols+c]) v=0;
    if(noise && Math.random()<noise) v=255-v;
    const p=((oy+y)*W+ox+x)*4; img.data[p]=img.data[p+1]=img.data[p+2]=v;
  }
  return img;
}
for (const [cell,cols,rows,noise] of [[3,301,201,0],[2,401,251,0],[4,151,101,0.02],[3,501,301,0.03]]) {
  const nsym=32, cap=STX.payloadCap(cols,rows,nsym);
  const chunk=rnd(cap);
  const meta={flags:1,idx:0,count:1,session:1234,total:cap,crc:STX.crc32(chunk),offset:0};
  const grid=STX.encodeFrame(meta,chunk,cols,rows,nsym);
  const W=(cols+20)*cell+100,H=(rows+20)*cell+80;
  const img=render(grid,cols,rows,cell,W,H,37,23,noise);
  const t0=Date.now(); const res=STX.decodeImage(img); const dt=Date.now()-t0;
  const ok=res.frame && res.frame.chunk.length===cap && res.frame.chunk.every((v,i)=>v===chunk[i]);
  console.log(`cell=${cell} ${cols}x${rows} noise=${noise} cap=${cap}B ->`, ok?'OK':'FAIL', res.error||'', res.frame?`corrected=${res.frame.corrected}`:'', dt+'ms');
}
