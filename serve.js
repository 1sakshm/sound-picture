// Local server for this computer only: node serve.js, then open http://localhost:8765
const http = require('http'), fs = require('fs'), path = require('path');
const FILES = { '/': 'index.html', '/index.html': 'index.html', '/modem.js': 'modem.js', '/codec.js': 'codec.js', '/sw.js': 'sw.js' };
http.createServer((req, res) => {
  const name = FILES[req.url.split('?')[0]];
  if (!name) { res.writeHead(404); return res.end(); }
  res.writeHead(200, { 'Content-Type': name.endsWith('.js') ? 'text/javascript' : 'text/html; charset=utf-8', 'Cache-Control': 'no-cache' });
  fs.createReadStream(path.join(__dirname, name)).pipe(res);
}).listen(8765, '127.0.0.1', () => console.log('http://localhost:8765'));
