import assert from "node:assert/strict";
import { mkdtemp, readFile, rm } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";
import { pathToFileURL } from "node:url";
import hdf5 from "h5wasm/node";
import { createHdf5Imports } from "../../ext/BcubeCGNSWasmExt/host.mjs";

const output = resolve(process.argv[2]);
const { instantiate } = await import(pathToFileURL(join(output, "julia.mjs")));
const { FS } = await hdf5.ready;
const directory = await mkdtemp(join(tmpdir(), "bcube-cgns-"));
const path = join(directory, "mesh.cgns");
try {
  FS.writeFile(path, await readFile(new URL("../assets/two-quads.cgns", import.meta.url)));
  const imports = host => ({
    cgns_hdf5: createHdf5Imports(hdf5, {
      string(offset, length) {
        const value = host.string(offset, length);
        // The Node build uses real filesystem paths. The browser build uses MEMFS.
        return value === "/mesh.cgns" ? path : value;
      },
    }),
  });
  const { instance } = await instantiate(await readFile(join(output, "check_two_quads.wasm")), { imports });
  assert.equal(instance.exports.check_two_quads(), 0);
} finally {
  await rm(directory, { recursive: true, force: true });
}
