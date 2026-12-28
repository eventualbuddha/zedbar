# Changelog

## [0.9.1](https://github.com/eventualbuddha/zedbar/compare/v0.9.0...v0.9.1) (2026-12-28)


### Performance Improvements

* **qrcode:** binarize images more than three times as fast ([122f08a](https://github.com/eventualbuddha/zedbar/commit/122f08a78191fda9c31a23ae8ccde7507898224a))

## [0.9.0](https://github.com/eventualbuddha/zedbar/compare/v0.8.4...v0.9.0) (2026-12-28)


### Features

* **qrcode:** read noisy and dark QR codes from module averages ([#115](https://github.com/eventualbuddha/zedbar/issues/115)) ([216797f](https://github.com/eventualbuddha/zedbar/commit/216797f2b9f95b9f5595c0cecc4d2adea13fc9b9))
* **qrcode:** read QR-only images faster with `QrScanMode::FastFirst` ([0e07908](https://github.com/eventualbuddha/zedbar/commit/0e079087006ad7c0fa9eb4d2cfdcd4d2cb2ea055))


### Bug Fixes

* **qrcode:** read QR codes seen at an angle ([6ccaed9](https://github.com/eventualbuddha/zedbar/commit/6ccaed943e4e0d47883f455405800645563ee57b))

## [0.8.4](https://github.com/eventualbuddha/zedbar/compare/v0.8.3...v0.8.4) (2026-12-28)


### Bug Fixes

* **qrcode:** read small QR codes on dark or white pages ([411d3c2](https://github.com/eventualbuddha/zedbar/commit/411d3c200c7443d35dd8d302285d9dcbf2b8059a))


### Performance Improvements

* **qrcode:** scan pages that hold a small code about 25% faster ([3267bd6](https://github.com/eventualbuddha/zedbar/commit/3267bd6ed71ad1494c2fe44a00138e1a39e2be0b))
* **scan:** stop region retries taking 20+ seconds on large photos ([ab44898](https://github.com/eventualbuddha/zedbar/commit/ab44898fb5f435f81f527af67008907a83f8e269))

## [0.8.3](https://github.com/eventualbuddha/zedbar/compare/v0.8.2...v0.8.3) (2026-12-27)


### Bug Fixes

* **image,wasm:** cap WASM decode limits and avoid extra image copies ([30b850f](https://github.com/eventualbuddha/zedbar/commit/30b850f5df56cae1d49c97f1ef68235fd27c27b4))
* **image,wasm:** cap WASM decode limits and avoid extra image copies ([ec1d948](https://github.com/eventualbuddha/zedbar/commit/ec1d948776acdea0ad969dcc53500675a47bda70))
* **qrcode:** find QR codes whose finder patterns are hidden by noise ([a2ae40a](https://github.com/eventualbuddha/zedbar/commit/a2ae40a008c6f23b9fdbeaa0b9c2cbf1186bb013))
* **qrcode:** preserve raw binary payloads, re-seed RNG, and harden projection ([#106](https://github.com/eventualbuddha/zedbar/issues/106)) ([f59ca3d](https://github.com/eventualbuddha/zedbar/commit/f59ca3d736408cf56428cb8843458ebe9ab11ec0))

## [0.8.2](https://github.com/eventualbuddha/zedbar/compare/v0.8.1...v0.8.2) (2026-12-27)


### Bug Fixes

* **qrcode,sqcode:** bound finder region work and check SQ sample bounds ([2658e8f](https://github.com/eventualbuddha/zedbar/commit/2658e8fce2db26f765176fb8d97410e0b9e9f684))
* **qrcode,sqcode:** bound finder region work and check SQ sample bounds ([12a6d5a](https://github.com/eventualbuddha/zedbar/commit/12a6d5ab2c1c87ad4b6e767a25600eb7480da5e6))
* **qrcode:** read large QR codes seen at an angle ([0ebf5dc](https://github.com/eventualbuddha/zedbar/commit/0ebf5dc2239a68c9a05e9ac4e421c419d219e16f))
* **qrcode:** read photos that hold dozens of QR codes ([539936b](https://github.com/eventualbuddha/zedbar/commit/539936b9c629e7dc47059a5ad6e4ef34cb92b9be))
* **qrcode:** stop reading Japanese text as Chinese when no encoding is given ([47e7d3b](https://github.com/eventualbuddha/zedbar/commit/47e7d3b023baf75508eec6ec78c2443cfec2f3ac))


### Performance Improvements

* **sqcode:** cut retry time by 30% with a faster search for SQ codes ([dc164fb](https://github.com/eventualbuddha/zedbar/commit/dc164fbe221093022304f888761b90527bf2d676))

## [0.8.1](https://github.com/eventualbuddha/zedbar/compare/v0.8.0...v0.8.1) (2026-12-26)


### Performance Improvements

* cut scan instructions by up to 50% by skipping flat background ([64db156](https://github.com/eventualbuddha/zedbar/commit/64db156bd8044a46079dfbbb3857374ee70a0fe0))
* **qrcode:** stop comparing an alignment pattern once it has lost ([6847b6e](https://github.com/eventualbuddha/zedbar/commit/6847b6e1089609812a349a1de85b49291286fb66))
* skip linear decoders in retry scans that discard their results ([0a7839f](https://github.com/eventualbuddha/zedbar/commit/0a7839fe4174e563359b128f3c7d0da4abe861bb))

## [0.8.0](https://github.com/eventualbuddha/zedbar/compare/v0.7.1...v0.8.0) (2026-12-26)


### Features

* **qrcode:** report the version, error correction, modes and ECI of a QR code ([f80a3b3](https://github.com/eventualbuddha/zedbar/commit/f80a3b3e600d8f48d9a86e2c4c8dd5b06b50289a))


### Bug Fixes

* **qrcode:** give every missing structured-append code a placeholder ([5e46d2c](https://github.com/eventualbuddha/zedbar/commit/5e46d2c8147518a6895da99bf67ac93e6619c446))


### Performance Improvements

* **scanner:** retry undecoded regions about 40% faster ([d30e1ab](https://github.com/eventualbuddha/zedbar/commit/d30e1abe3f28fe0548c2691c19b34c3739593e09))

## [0.7.1](https://github.com/eventualbuddha/zedbar/compare/v0.7.0...v0.7.1) (2026-12-26)


### Bug Fixes

* **qrcode:** prefer valid UTF-8 over Big5 when guessing a charset ([a5fa971](https://github.com/eventualbuddha/zedbar/commit/a5fa97166aad4efbc6ec86984cac5adcdf525f89))


### Performance Improvements

* **qrcode:** keep small, cluttered images from taking seconds to scan ([f5682c2](https://github.com/eventualbuddha/zedbar/commit/f5682c2adf44de532dcf4f28d57912efba200884))
* **scanner:** scan 10-45% faster by not hashing on every edge ([3d12d80](https://github.com/eventualbuddha/zedbar/commit/3d12d80c700556a0cd3695326e42788cd0007792))

## [0.7.0](https://github.com/eventualbuddha/zedbar/compare/v0.6.0...v0.7.0) (2026-10-02)


### Features

* **qrcode:** correct the sampling grid from the timing patterns ([feb1baf](https://github.com/eventualbuddha/zedbar/commit/feb1bafa6eb817d02d32dbaa934e101868572ccc))
* **qrcode:** correct the sampling grid from the timing patterns ([3d449f4](https://github.com/eventualbuddha/zedbar/commit/3d449f4adb01846cf0b758169023e49fabd47b36))

## [0.6.0](https://github.com/eventualbuddha/zedbar/compare/v0.5.2...v0.6.0) (2026-10-02)


### Features

* **scanner:** retry a smoothed copy of halftone scans ([4f71901](https://github.com/eventualbuddha/zedbar/commit/4f71901bd14040e1fc0257b4578f341fbbb386ea))
* **scanner:** retry large images at reduced resolution ([4e2993a](https://github.com/eventualbuddha/zedbar/commit/4e2993a2cc045995a0b4b3cb7b442b8f7e9aafc7))
* **scanner:** retry photos of screens and halftone scans ([aac69ec](https://github.com/eventualbuddha/zedbar/commit/aac69ec322cad0181b762dff5e72bb183d09c140))

## [0.5.2](https://github.com/eventualbuddha/zedbar/compare/v0.5.1...v0.5.2) (2026-09-28)


### Bug Fixes

* recover QR codes with an erased finder bar ([4835f04](https://github.com/eventualbuddha/zedbar/commit/4835f0442ad92c85e29599b9383fa05e779f579d))
* recover QR codes with an erased finder bar ([e1fbe40](https://github.com/eventualbuddha/zedbar/commit/e1fbe40c4544a46b23c0b3dbc809662907695ae2))

## [0.5.1](https://github.com/eventualbuddha/zedbar/compare/v0.5.0...v0.5.1) (2026-08-15)


### Bug Fixes

* **cli:** say why an image could not be scanned ([792961a](https://github.com/eventualbuddha/zedbar/commit/792961a1638ad8218889041da1d597c915e1a576))
* **qrcode:** correct GS1, encoding and structured-append decoding, and five overflow traps ([daa7edd](https://github.com/eventualbuddha/zedbar/commit/daa7eddd974285122142bcb3c1ab2648c6e2536a))
* **qrcode:** correct three faults in QR text extraction ([ce40222](https://github.com/eventualbuddha/zedbar/commit/ce40222a045425e70e5bc7ff47a1872b2c14cb07))
* **qrcode:** keep the alignment-pattern centre inside the image ([932002c](https://github.com/eventualbuddha/zedbar/commit/932002c8c2e55f3a7fa8ab5f9f6b7c10f707b24b))
* **qrcode:** make the second homography builder survive runaway corners ([34ab80e](https://github.com/eventualbuddha/zedbar/commit/34ab80e496977be05c45c7d73ca0fd548678b5b4))
* **qrcode:** reject an alignment-pattern corner outside the image ([08e223e](https://github.com/eventualbuddha/zedbar/commit/08e223e99c2d3ccd49af927d6801a43e99836ace))
* **qrcode:** report an incomplete structured-append group as partial ([d503fdc](https://github.com/eventualbuddha/zedbar/commit/d503fdccc77b7cc82f619f2bd2695f7f71128550))
* **qrcode:** saturate the turn test the way the distance test already does ([c8bcea5](https://github.com/eventualbuddha/zedbar/commit/c8bcea54cb8656394329eb812c1f6c329a206eef))
* **qrcode:** stop three more corner computations from trapping ([c29b7a5](https://github.com/eventualbuddha/zedbar/commit/c29b7a570903c7e3f1afab408c88841353425695))
* reject a zero-width reference character instead of dividing by it ([cc927f2](https://github.com/eventualbuddha/zedbar/commit/cc927f29317af5b8c8ae5157c1cffa82ed7a8e44))
* **scanner:** take only 2D symbols from a retried finder region ([14f9ce0](https://github.com/eventualbuddha/zedbar/commit/14f9ce03af27298d899ef69b5391748a4272ad13))
* **zedbarimg:** keep incomplete symbols out of the decoded output ([018449b](https://github.com/eventualbuddha/zedbar/commit/018449bc5c7182da4a036053aa0289ced17f2e43))

## [0.5.0](https://github.com/eventualbuddha/zedbar/compare/v0.4.2...v0.5.0) (2026-08-15)


### ⚠ BREAKING CHANGES

* `Symbol::data()` returns the raw bit matrix for SQ Code symbols rather than its base64 encoding, and `Symbol::raw_data()` returns `None` for them. Callers wanting the previous value should base64-encode `data()`. `zedbarimg` prints the decoded bytes where it used to print base64.

### Bug Fixes

* correct EAN add-on indexing, checksum-suppressed length, and i25 exit check ([e174c8c](https://github.com/eventualbuddha/zedbar/commit/e174c8c1613ac2ff726e874c5a22d8fc608d7ee0))
* **databar:** repair the output buffer layout and expanded bit feeder ([e32104f](https://github.com/eventualbuddha/zedbar/commit/e32104faa37931c46da6b89118bdfc7348cbd5b0))
* **qrcode:** bound the undecoded-region search and the retry that consumes it ([4f71022](https://github.com/eventualbuddha/zedbar/commit/4f710227f4269474e534876cc50b9c9d000acb84))
* **qrcode:** read the corner bounds shift with C's operator precedence ([49663a9](https://github.com/eventualbuddha/zedbar/commit/49663a9d59b6033e7064bab132cb95ec5bfa6d6d))
* report SQ Code payloads as bytes instead of base64 ([0134c37](https://github.com/eventualbuddha/zedbar/commit/0134c37a7de0a956c82f732956aa34610d596911))
* reset decoder state between images and cap regions on every exit ([9b8a49f](https://github.com/eventualbuddha/zedbar/commit/9b8a49fa30ec25dafdb7515c9cc8156b6b34cdb6))
* **scanner:** reject flat 2nd differentials when detecting edges ([044a8d5](https://github.com/eventualbuddha/zedbar/commit/044a8d56a31e4ecefcba80237d322cd5975eb948))
* **sqcode:** stop reporting the base64 payload with a trailing NUL ([74277c4](https://github.com/eventualbuddha/zedbar/commit/74277c426c929db93d529262ed0821a18017c09b))
* stop imposing a four-character minimum on Code 93 and Code 128 ([0659320](https://github.com/eventualbuddha/zedbar/commit/06593204bbe3b24c53cc1ed6eca0b95736a557c6))

## [0.4.2](https://github.com/eventualbuddha/zedbar/compare/v0.4.1...v0.4.2) (2026-08-13)


### Bug Fixes

* **codabar:** compute width products in 64 bits like the C decoder ([d58f3e0](https://github.com/eventualbuddha/zedbar/commit/d58f3e039bce5392bb2bfd8de52c31474f60dbf9))
* **code128:** preserve character count during postprocess ([#61](https://github.com/eventualbuddha/zedbar/issues/61)) ([02f9258](https://github.com/eventualbuddha/zedbar/commit/02f92580942435b8a351f3b8c69985e865a9c919))
* **code39:** report the stop character as '?' and bound the buffer ([a759d67](https://github.com/eventualbuddha/zedbar/commit/a759d67536c4e52d1f6d5dae71bbc1eb55a5ac09))
* **code93:** take the Code 93 lock and abort on a rejected stop ([b791107](https://github.com/eventualbuddha/zedbar/commit/b791107ba1ba2c44982b487aa84b61344fcd9a48))
* **decoder:** only release the shared lock to the symbology holding it ([e035b08](https://github.com/eventualbuddha/zedbar/commit/e035b089b7538a2a7def65208cc77bc70399e8e3))
* **demo:** fill the canvas white before drawing the image ([7eebd27](https://github.com/eventualbuddha/zedbar/commit/7eebd271dfe41465a6ca2f2188c0b104b590e47c))
* **ean:** stop panicking when merging incompatible partial halves ([c3a0e73](https://github.com/eventualbuddha/zedbar/commit/c3a0e73704fbb275b9a326a2b1be00eb09eef2ec))
* **i25:** reject invalid element widths and bound the holding buffer ([b38e9a5](https://github.com/eventualbuddha/zedbar/commit/b38e9a5b26402d0c6f11766a1cf006aa9d9d1a9f))
* **image:** composite transparency over white before scanning ([6931f43](https://github.com/eventualbuddha/zedbar/commit/6931f43dcb04423bf9d4b44398cf225f1b9e721c))
* **image:** stop panicking on empty images and out-of-range crops ([3c7bde4](https://github.com/eventualbuddha/zedbar/commit/3c7bde4c6a42b830a24683bfb4b8cf9b3d947459))
* **symbol:** report Right and Down the way zbar defines them ([199989b](https://github.com/eventualbuddha/zedbar/commit/199989b5b723b0a49b276ed9dc8c2fc5f2013c5e))

## [0.4.1](https://github.com/eventualbuddha/zedbar/compare/v0.4.0...v0.4.1) (2026-05-11)


### Bug Fixes

* **qrcode:** report tight per-triplet failure regions for retry ([#55](https://github.com/eventualbuddha/zedbar/issues/55)) ([f80dcb6](https://github.com/eventualbuddha/zedbar/commit/f80dcb685aad8c9972d4515ac0669ec1fba959b1))

## [0.4.0](https://github.com/eventualbuddha/zedbar/compare/v0.3.1...v0.4.0) (2026-05-08)


### Features

* expose symbol position points and bounding rectangle ([#52](https://github.com/eventualbuddha/zedbar/issues/52)) ([4ab6720](https://github.com/eventualbuddha/zedbar/commit/4ab67200aadb5a9ed0e4bc599b975ee814b94367))

## [0.3.1](https://github.com/eventualbuddha/zedbar/compare/v0.3.0...v0.3.1) (2026-05-07)


### Bug Fixes

* better handle noisy images ([#50](https://github.com/eventualbuddha/zedbar/issues/50)) ([1d5db4a](https://github.com/eventualbuddha/zedbar/commit/1d5db4a3e53515da4633a661785bbe554eabdd8d))

## [0.3.0](https://github.com/eventualbuddha/zedbar/compare/v0.2.5...v0.3.0) (2026-05-06)


### Features

* make `DecoderConfig::new()` start empty ([#48](https://github.com/eventualbuddha/zedbar/issues/48)) ([269a961](https://github.com/eventualbuddha/zedbar/commit/269a9614f2e356cb055692296ff9c2ec31edab2c))

## [0.2.5](https://github.com/eventualbuddha/zedbar/compare/v0.2.4...v0.2.5) (2026-04-21)


### Bug Fixes

* detect small QR codes in heavily noisy images via multi-region retry ([#45](https://github.com/eventualbuddha/zedbar/issues/45)) ([898b671](https://github.com/eventualbuddha/zedbar/commit/898b67124fc9be2871a54ad2c6d18c315664d881))
* enable `retry_undecoded_regions` in zedbarimg for small QR codes ([#43](https://github.com/eventualbuddha/zedbar/issues/43)) ([0319202](https://github.com/eventualbuddha/zedbar/commit/03192020f146150f508ea6d87f4f2bb0d6c447f0))

## [0.2.4](https://github.com/eventualbuddha/zedbar/compare/v0.2.3...v0.2.4) (2026-04-19)


### Bug Fixes

* correct EAN-8 digit reversal and QR finder buffer corruption ([#40](https://github.com/eventualbuddha/zedbar/issues/40)) ([e34ef7f](https://github.com/eventualbuddha/zedbar/commit/e34ef7fb3868684eafa06e8d6cf1e856314196d6))

## [0.2.3](https://github.com/eventualbuddha/zedbar/compare/v0.2.2...v0.2.3) (2026-04-18)


### Bug Fixes

* allow reading binary QR/SQ code data ([#37](https://github.com/eventualbuddha/zedbar/issues/37)) ([ca5ca98](https://github.com/eventualbuddha/zedbar/commit/ca5ca9840c4a6f722eb7bf39dc6524e6afd2a6bb))

## [0.2.2](https://github.com/eventualbuddha/zedbar/compare/v0.2.1...v0.2.2) (2026-04-18)


### Bug Fixes

* detect small QR codes in large images via crop+upscale ([#30](https://github.com/eventualbuddha/zedbar/issues/30)) ([c545cb2](https://github.com/eventualbuddha/zedbar/commit/c545cb264dd19f9521e3fa49cdb1844a0e0ba12c))
* improve QR detection for images with many QR codes ([#33](https://github.com/eventualbuddha/zedbar/issues/33)) ([b503f35](https://github.com/eventualbuddha/zedbar/commit/b503f3528f42716926b01c0261b4e1983cfadb79))

## [0.2.1](https://github.com/eventualbuddha/zedbar/compare/v0.2.0...v0.2.1) (2026-02-11)


### Bug Fixes

* remove deprecated command parameter from release-please v4 ([#16](https://github.com/eventualbuddha/zedbar/issues/16)) ([6532d1e](https://github.com/eventualbuddha/zedbar/commit/6532d1e7467746cc43dc494243fead25d373783f))
* simplify release-please to use release-type: rust ([#17](https://github.com/eventualbuddha/zedbar/issues/17)) ([cb11a9d](https://github.com/eventualbuddha/zedbar/commit/cb11a9d3102225efe8ca9ad9e4a59545e96c9cac))

## [0.2.0](https://github.com/eventualbuddha/zedbar/compare/v0.1.1...v0.2.0) (2026-02-07)


### Features

* add zedbarimg CLI for npm with WebP support ([#13](https://github.com/eventualbuddha/zedbar/issues/13)) ([5c034dc](https://github.com/eventualbuddha/zedbar/commit/5c034dcb313ae0412399270ffcd9342941f696a3))


### Bug Fixes

* remove deprecated command parameter from release-please v4 ([#16](https://github.com/eventualbuddha/zedbar/issues/16)) ([6532d1e](https://github.com/eventualbuddha/zedbar/commit/6532d1e7467746cc43dc494243fead25d373783f))
* simplify release-please to use release-type: rust ([#17](https://github.com/eventualbuddha/zedbar/issues/17)) ([cb11a9d](https://github.com/eventualbuddha/zedbar/commit/cb11a9d3102225efe8ca9ad9e4a59545e96c9cac))
