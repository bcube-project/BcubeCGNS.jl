const text = new TextEncoder();
const numericTypes = [
  Uint8Array, Int8Array, Int32Array, BigInt64Array, Float32Array, Float64Array,
];

function encodeValue(entity) {
  const { value, shape } = entity;
  if (typeof value === "string") {
    const bytes = text.encode(value);
    const result = new Uint8Array(bytes.length + 1);
    result.set(bytes, 1);
    return result;
  }

  const kind = numericTypes.indexOf(value?.constructor) + 1;
  if (!kind || !shape || shape.length > 3) {
    throw new Error(`Type HDF5 non pris en charge (${entity.dtype})`);
  }

  const offset = 2 + 4 * shape.length;
  const result = new Uint8Array(offset + value.byteLength);
  result[0] = kind;
  result[1] = shape.length;
  const header = new DataView(result.buffer);
  // HDF5 uses C order. Reverse the dimensions to preserve the same elements in Julia.
  for (const [index, length] of [...shape].reverse().entries()) {
    header.setUint32(2 + 4 * index, length, true);
  }
  result.set(new Uint8Array(value.buffer, value.byteOffset, value.byteLength), offset);
  return result;
}

export function createHdf5Imports(hdf5, host) {
  let file;
  let reply = new Uint8Array();
  const empty = () => new Uint8Array();
  const flag = value => Uint8Array.of(Number(value));

  function read(operation, path, name) {
    if (operation === 0) {
      if (file) throw new Error("Un fichier HDF5 est déjà ouvert");
      const opened = new hdf5.File(path, "r");
      if (opened.file_id < 0n) throw new Error("Impossible d’ouvrir le fichier HDF5");
      file = opened;
      return empty();
    }
    if (operation === 1) {
      try {
        file.close();
      } finally {
        file = undefined;
      }
      return empty();
    }

    const object = path === "/" ? file : file.get(path);
    switch (operation) {
      case 2:
        return flag(object instanceof hdf5.Group);
      case 3: {
        const keys = object.keys();
        return text.encode(keys.length ? keys.join("\0") + "\0" : "");
      }
      case 4:
        return flag(object instanceof hdf5.Dataset);
      case 5:
        return flag(object != null && Object.hasOwn(object.attrs, name));
      case 6:
        return encodeValue(object.attrs[name]);
      case 7:
        return encodeValue(object);
      default:
        throw new Error(`Opération HDF5 inconnue (${operation})`);
    }
  }

  return {
    request(operation, pathOffset, pathLength, nameOffset, nameLength) {
      try {
        reply = read(operation, host.string(pathOffset, pathLength), host.string(nameOffset, nameLength));
        return reply.length;
      } catch (error) {
        reply = text.encode(error?.message || String(error));
        return -reply.length;
      }
    },
    reply_word(offset) {
      let word = 0n;
      for (let index = Math.min(7, reply.length - offset - 1); index >= 0; index--) {
        word = (word << 8n) | BigInt(reply[offset + index]);
      }
      return word;
    },
  };
}
