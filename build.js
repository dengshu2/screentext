// Inline src/core.js into the two pages -> sender.html / receiver.html (single-file, offline)
const fs = require('fs'), path = require('path');
const core = fs.readFileSync(path.join(__dirname, 'src/core.js'), 'utf8').replace("if (typeof module !== 'undefined') module.exports = STX;", '');
for (const name of ['sender.html', 'receiver.html']) {
  const html = fs.readFileSync(path.join(__dirname, 'src', name), 'utf8').replace('/*@@CORE@@*/', () => core);
  fs.writeFileSync(path.join(__dirname, name), html);
  console.log('built', name, (html.length / 1024).toFixed(1) + ' KB');
}
