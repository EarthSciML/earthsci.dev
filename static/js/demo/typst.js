// Renders an edited document's Typst source in the browser with typst.ts.
// (Unedited examples show pages pre-rendered at site build.) typst.ts is
// several megabytes, so it loads only when first needed.
//
// Documents import the `esm` package (`#import "@preview/esm:0.1.0": *`),
// which is not on Typst Universe: the EarthSciAST docs bundle serves it as
// /ast/typst/preview/esm-0.1.0.tar.gz (data/demo.toml `typst`). typst.ts
// fetches every package through FetchPackageRegistry.resolvePath, so that one
// method is redirected for `esm`; its own imports (e.g. typsium) still come
// from packages.typst.org.

let ready = null;

function init(settings, base) {
  if (ready) return ready;
  ready = (async () => {
    const mod = await import(settings.typst_ts);
    const { $typst, TypstSnippet, FetchPackageRegistry } = mod;
    if (!$typst || !TypstSnippet || !FetchPackageRegistry) throw new Error('typst.ts did not load');
    const pkgRoot = new URL(base + settings.typst, location.href).href;
    const resolvePath = FetchPackageRegistry.prototype.resolvePath;
    FetchPackageRegistry.prototype.resolvePath = function (spec) {
      if (spec.namespace === 'preview' && spec.name === 'esm') return pkgRoot + 'preview/esm-' + spec.version + '.tar.gz';
      return resolvePath.call(this, spec);
    };
    $typst.setCompilerInitOptions({ getModule: () => settings.typst_compiler_wasm });
    $typst.setRendererInitOptions({ getModule: () => settings.typst_renderer_wasm });
    $typst.use(TypstSnippet.fetchPackageRegistry());
    return $typst;
  })();
  ready.catch(() => { ready = null; });
  return ready;
}

// SVG markup for the whole document.
export async function renderTypst(source, settings, base) {
  const $typst = await init(settings, base);
  return $typst.svg({ mainContent: source });
}
