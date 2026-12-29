import {mkdirSync, readFileSync, renameSync, rmSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';
import {isDeepStrictEqual} from 'node:util';

// Both journals must survive interrupted writes. The same codec verifies that
// factoring the data does not change the records a subsequent edit will see.
export function localStore(root, name, encode, decode) {
  const path = join(root, name + '.json');
  function read() {
    let input;
    try { input = readFileSync(path,'utf8'); }
    catch (error) {
      if (error.code === 'ENOENT') return encode([]);
      throw error;
    }
    try { return JSON.parse(input); }
    catch { throw Error('Invalid local heuristic data in ' + name); }
  }

  function edit(change) {
    mkdirSync(root,{recursive:true,mode:0o700});
    const lock = path + '.lock';
    writeFileSync(lock,'',{flag:'wx',mode:0o600});
    try {
      const before = read();
      const rows = decode(structuredClone(before));
      const result = change(rows);
      const next = encode(rows);
      if (!isDeepStrictEqual(before,next)) {
        const text = JSON.stringify(next) + '\n';
        if (!isDeepStrictEqual(decode(JSON.parse(text)),rows)) throw Error('Local replay mismatch');
        const temp = path + '.' + process.pid + '.tmp';
        writeFileSync(temp,text,{flag:'wx',mode:0o600});
        renameSync(temp,path);
      }
      return result;
    } finally { rmSync(lock); }
  }
  return {read:() => decode(read()),edit};
}
