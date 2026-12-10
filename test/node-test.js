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
// render + decode (BW)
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
  const nsym=32, cap=STX.payloadCap(cols,rows,nsym,1);
  const chunk=rnd(cap);
  const meta={flags:1,idx:0,count:1,session:1234,total:cap,crc:STX.crc32(chunk),offset:0};
  const grid=STX.encodeFrame(meta,chunk,cols,rows,nsym,1);
  const W=(cols+20)*cell+100,H=(rows+20)*cell+80;
  const img=render(grid,cols,rows,cell,W,H,37,23,noise);
  const t0=Date.now(); const res=STX.decodeImage(img); const dt=Date.now()-t0;
  const ok=res.frame && !res.color && res.frame.chunk.length===cap && res.frame.chunk.every((v,i)=>v===chunk[i]);
  console.log(`[BW] cell=${cell} ${cols}x${rows} noise=${noise} cap=${cap}B ->`, ok?'OK':'FAIL', res.error||'', res.frame?`corrected=${res.frame.corrected}`:'', dt+'ms');
  if(!ok) process.exitCode = 1;
}

// render + decode (8-color, incl. YUV 4:2:0 chroma subsampling & night-light tint)
function renderColor(grid, cols, rows, cell, W, H, ox, oy, opts={}){
  const img={width:W,height:H,data:new Uint8ClampedArray(W*H*4)};
  for(let i=0;i<W*H;i++){const v=(Math.random()*255)|0;img.data[i*4]=v;img.data[i*4+1]=(v*7)&255;img.data[i*4+2]=v;img.data[i*4+3]=255;}
  const Q=STX.QUIET, cw=(cols+2*Q)*cell, ch=(rows+2*Q)*cell;
  for(let y=0;y<ch;y++)for(let x=0;x<cw;x++){
    const c=Math.floor(x/cell)-Q, r=Math.floor(y/cell)-Q;
    let rgb=[255,255,255];
    if(c>=0&&r>=0&&c<cols&&r<rows) rgb=STX.PALETTE[grid[r*cols+c]];
    let [rr,gg,bb]=rgb;
    if(opts.tint){ // simulate warm night-light + lower contrast
      rr = Math.round(18 + rr * 0.88);
      gg = Math.round(14 + gg * 0.80);
      bb = Math.round(10 + bb * 0.62);
    }
    if(opts.noise && Math.random()<opts.noise){ rr=255-rr; gg=255-gg; bb=255-bb; }
    const p=((oy+y)*W+ox+x)*4; img.data[p]=rr; img.data[p+1]=gg; img.data[p+2]=bb; img.data[p+3]=255;
  }
  if(opts.yuv420){ // simulate YUV 4:2:0 2x2 chroma subsampling (RDP / JPEG)
    const d=img.data;
    for(let y=0;y<H-1;y+=2)for(let x=0;x<W-1;x+=2){
      const ps=[((y)*W+x)*4,((y)*W+x+1)*4,((y+1)*W+x)*4,((y+1)*W+x+1)*4];
      const Ys=[]; let cb=0, cr=0;
      for(const p of ps){
        const r=d[p],g=d[p+1],b=d[p+2];
        const Y=0.299*r+0.587*g+0.114*b;
        Ys.push(Y); cb+=-0.1687*r-0.3313*g+0.5*b; cr+=0.5*r-0.4187*g-0.0813*b;
      }
      cb/=4; cr/=4;
      for(let i=0;i<4;i++){
        const p=ps[i], Y=Ys[i];
        d[p]=Math.max(0,Math.min(255,Math.round(Y+1.402*cr)));
        d[p+1]=Math.max(0,Math.min(255,Math.round(Y-0.34414*cb-0.71414*cr)));
        d[p+2]=Math.max(0,Math.min(255,Math.round(Y+1.772*cb)));
      }
    }
  }
  return img;
}
for (const [cell,cols,rows,opts,label] of [
  [4,301,201,{},'clean'],
  [3,301,201,{},'3px-clean'],
  [4,251,151,{yuv420:true},'4px-yuv420'],
  [4,251,151,{tint:true,yuv420:true},'4px-tint+yuv420'],
  [4,301,201,{noise:0.02,yuv420:true},'4px-noise2%+yuv420'],
  [4,461,231,{yuv420:true},'1080p-full-4px-yuv420']
]) {
  const nsym=32, cap=STX.payloadCap(cols,rows,nsym,3);
  const chunk=rnd(cap);
  const meta={flags:3,idx:0,count:1,session:5678,total:cap,crc:STX.crc32(chunk),offset:0};
  const grid=STX.encodeFrame(meta,chunk,cols,rows,nsym,3);
  const W=(cols+20)*cell+100,H=(rows+20)*cell+80;
  const img=renderColor(grid,cols,rows,cell,W,H,37,23,opts);
  const t0=Date.now(); const res=STX.decodeImage(img); const dt=Date.now()-t0;
  const ok=res.frame && res.color && res.frame.chunk.length===cap && res.frame.chunk.every((v,i)=>v===chunk[i]);
  console.log(`[C8 ${label}] cell=${cell} ${cols}x${rows} cap=${cap}B ->`, ok?'OK':'FAIL', res.error||'', res.frame?`corrected=${res.frame.corrected} ${res.method}`:'', dt+'ms');
  if(!ok) process.exitCode = 1;
}

// suggestName tests (extracted directly from src/receiver.html)
{
  const fs = require('fs'), path = require('path'), vm = require('vm');
  const html = fs.readFileSync(path.join(__dirname, '../src/receiver.html'), 'utf8');
  const m = html.match(/function sanitizeTag\([\s\S]*?\n  function addLog\(/);
  if (!m) throw new Error('failed to extract suggestName from src/receiver.html');
  const snippet = m[0].replace(/\n  function addLog\($/, '\n;module.exports = { suggestName, sanitizeTag };');
  const sandbox = { module: { exports: {} }, localStamp: () => '20261210-110000' };
  vm.runInNewContext(snippet, sandbox);
  const { suggestName } = sandbox.module.exports;
  const stamp = '20261210-110000';
  const cases = [
    [
      'legacy-bdoc-spark-gen',
      `SPARK_SQL_SCRIPT=$(cat << 'EOF'\nspark.sql("INSERT OVERWRITE TABLE ydy_dw_db01.dw_user_msisdn_status_df SELECT 1")\nEOF\n)\nSPARK_CONF="--name dw_user_msisdn_status_df"\nsh /home/x/spark3_scala_cli_user03_client.sh "$SPARK_CONF" "$SPARK_SQL_SCRIPT"`,
      '20261210-110000_dw_user_msisdn_status_df.sh'
    ],
    [
      'legacy-bdoc-drop-part-with-catch-exception',
      `# SPARK_SQL_SCRIPT\nSPARK_SQL_SCRIPT=$(cat << 'EOF'\nval fullTableName = "ydy_dw_db01.dw_user_msisdn_status_df"\ntry { spark.sql("ALTER TABLE " + fullTableName + " DROP IF EXISTS PARTITION (dt='20250101');") } catch { case e: Exception => println(e) }\nEOF\n)\nSPARK_CONF="--name dw_user_msisdn_status_df"\nsh /home/x/spark3_scala_cli_user03_client.sh "$SPARK_CONF" "$SPARK_SQL_SCRIPT"`,
      '20261210-110000_dw_user_msisdn_status_df_drop_part.sh'
    ],
    [
      'modern-spark-shell-with-echo-error',
      `#!/bin/bash\nkinit -kt /home/tysc/keytab/a.keytab a@X\nif [ $? -ne 0 ]; then\n  echo "[ERROR] Kerberos认证失败"\nfi\nspark-shell --name dw_rh_user_terminal_di -i /tmp/a.scala`,
      '20261210-110000_dw_rh_user_terminal_di.sh'
    ],
    [
      'real-spark-error-log',
      `26/12/10 10:20:01 INFO SparkContext: Submitted application application_1760000000000_12345\n26/12/10 10:25:12 ERROR YarnScheduler: Lost executor 4\nCaused by: java.lang.OutOfMemoryError: Java heap space\n\tat org.apache.spark.sql.execution.UnsafeRow.copy(UnsafeRow.java:100)`,
      '20261210-110000_application_1760000000000_12345_error.log'
    ],
    [
      'real-info-log',
      `[INFO] 开始生成表\n[INFO] 处理完成，耗时 12s`,
      '20261210-110000_log.log'
    ],
    [
      'sql-insert',
      `-- 日常口径\nWITH t1 AS (SELECT 1)\nINSERT OVERWRITE TABLE ydy_dw_db01.dw_demo_di\nSELECT * FROM t1`,
      '20261210-110000_dw_demo_di.sql'
    ],
    [
      'python-with-exception',
      `import os\ndef run():\n    try:\n        pass\n    except Exception as e:\n        print(e)\n`,
      '20261210-110000_script.py'
    ],
    [
      'physical-plan',
      `== Physical Plan ==\n*(1) Project [msisdn#1]\n+- FileScan orc ydy_dw_db01.dw_demo`,
      '20261210-110000_physical_plan.txt'
    ],
    [
      'json-payload',
      `{"app": "screentext", "ok": true}`,
      '20261210-110000.json'
    ],
    [
      'markdown-doc',
      `# 号码状态模型评估\n\n## 背景\n- 覆盖率 80%`,
      '20261210-110000_号码状态模型评估.md'
    ],
    [
      'plain-text-sanitize',
      `===\n[会议纪要] 2026/12/10: 号码状态(80%->90%)`,
      '20261210-110000_会议纪要_2026_12_10_号码状态_80.txt'
    ]
  ];
  let pass = 0;
  for (const [label, text, expected] of cases) {
    const got = suggestName(text, stamp);
    const ok = got === expected;
    if (ok) pass++;
    else {
      console.error(`[suggestName FAIL] ${label}: expected=${expected}, got=${got}`);
      process.exitCode = 1;
    }
  }
  console.log(`[suggestName] ${pass}/${cases.length} passed`);
}
