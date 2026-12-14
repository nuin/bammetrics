#!/usr/bin/env python3
"""Write tests/data/illumina, the committed Illumina run-folder fixtures of wave W35.

    python3 tests/data/make_illumina_fixtures.py [--out DIR] [--cache DIR]
    python3 tests/data/make_illumina_fixtures.py --verify

The tree holds (R25 of docs/superpowers/plans/2026-12-13-w35-bcl-run-folder.md):

  * files copied from Picard 3.5.0's `testdata/picard/illumina` (MIT licence), each checked
    against MANIFEST (SHA-256 of the cache file), in the same relative paths;
  * a synthetic `InterOp/TileMetricsOut.bin` beside the `Data` of each BCL folder, so that
    CheckIlluminaDirectory finds its expected tiles (run_folder.placeholder_tile_metrics);
  * the synthetic folders of `synthetic/` (run_folder.py).

The cache is `~/.cache/bammetrics/picard-testdata/testdata/picard/illumina`, a sparse checkout of
github.com/broadinstitute/picard at tag 3.5.0. Dropped on purpose: `.bak`, SAM and FASTQ files,
barcode `.gz` files, `._*` files, and the folders 125T125T, 151T8B8B151T_cbcl, tileRuns/NovaSeq,
tileRuns/C2MFAACXX, 130318 and metrics-mismatch, which stay in the cache (too big for the tree).
`--verify` checks the committed tree against MANIFEST and exits 1 on a difference; the cache is
not needed.

Wave W36 (R28 of docs/superpowers/plans/2026-12-14-w36-barcode-matcher.md) adds, with their SHA-256 in
`illumina_w36_manifest.json` beside this script (rows of cache files, and `derived` rows of files this
script writes): the CBCL lane `151T8B8B151T_cbcl` (CBCLs, filters, `barcodeData.1`, the two shipped
barcode files and `s.locs` cut to 50 positions), `CollectIlluminaBasecallingMetrics/25T8B25T` whole,
the filters and clocs of `125T125T`, `barcode_params/25T8B8B25T.library.params` and the derived
`barcode_params/25T8B8B25T_dual.txt`, and four synthetic folders (`barcode_calls`, `bcl_low_quality`,
`cbcl_barcodes`, `barcode_txt`). The W35 folders keep their bytes."""
import argparse
import hashlib
import json
import random
import shutil
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "concordance"))

import run_folder  # noqa: E402

TREE = ROOT / "tests" / "data" / "illumina"
CACHE = Path.home() / ".cache" / "bammetrics" / "picard-testdata" / "testdata" / "picard" / "illumina"

LANE_TESTS = "IlluminaLaneMetricsCollectorTest"
LANE_FOLDERS = ["130321_SL-MAK_0035_FC000000000-A306B", "130401_SL-HAC_0022_BH07PBADXX",
                "tileRuns/A67HY", "tileRuns/A7LE0", "tileRuns/H7BATADXX", "tileRuns/H7H7RADXX",
                "missing_phasing"]
READER_FILES = ["tile_1101.filter", "s_1_6.locs", "s_1_7.locs", "s_3_2102.clocs",
                "s_1_1101_pos.txt", "s_2_1101_pos.txt"]
# folder -> (data suffixes copied under Data, lanes and tiles of the synthetic TileMetricsOut.bin)
BCL_FOLDERS = {
    "25T8B25T": ((".bcl", ".filter", ".clocs"), {1: [1101, 1201, 2101]}),
    "25T8B8B25T": ((".bcl", ".filter", ".locs"), {1: [1101], 2: [1201]}),
    "25T8B8B25T_hiseqx": ((".bcl.gz", ".filter", ".locs"), {1: [1101, 1102]}),
}

# relative path -> SHA-256 of the cache file; filled by `--print-manifest`.
MANIFEST = {
    "25T8B25T/Data/Intensities/BaseCalls/L001/C1.1/s_1_1101.bcl":
        "53fc08bf02fe4f2c186c630720b8537dbb41a37de52d0f3c3c0ffc8d8f5b7fe0",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C1.1/s_1_1201.bcl":
        "b621a97b70304360322aceec2879f7aae341522d4d08b2fdec0164bfa4d31088",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C1.1/s_1_2101.bcl":
        "f8a2ee6c47f29fcf87aaa2f903fce021ddb30d82baacc89bc1e98968b604d031",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C10.1/s_1_1101.bcl":
        "a51c5c17ff6afec8b9ed6d9ba1c2cdc74e32abc4c3ba782782559084147f8458",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C10.1/s_1_1201.bcl":
        "581a668cdf0d519fbb50d41c338da917cd83b3acf0f8b3eec79547ee91932795",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C10.1/s_1_2101.bcl":
        "45e3949ea43d7fc96da95354117736b1b9d173ed744b675a39f398563a38961f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C11.1/s_1_1101.bcl":
        "51e2675c46714755ee16641acd0e300162abab9bdfabda3c0e27fb51fcde06fa",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C11.1/s_1_1201.bcl":
        "fdddc19a23bbd76b6455b7a19cf277ca635f6cc3b68eabe64947160854133053",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C11.1/s_1_2101.bcl":
        "f5d7e425e2c860246d545e5aa06585f5964302a0b0b2428a6c788914469dffc3",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C12.1/s_1_1101.bcl":
        "c4b3a34587eb0761816f3b95bee81cb1139fd14a22be4fc031d8a81778c5646c",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C12.1/s_1_1201.bcl":
        "a57a4428c9e0e02fc47f3221411d90584c77f696cc1dda1005c25ccc08b0fb0e",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C12.1/s_1_2101.bcl":
        "29f273574afe9f833bdefb9ff0d8bf3f5b08a89709b3e199c8b7ba3c8cb560e0",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C13.1/s_1_1101.bcl":
        "2d4c5764702e19fc0e8042af20f91f50bcffc70160978b66ecc0cde8a465b99b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C13.1/s_1_1201.bcl":
        "6d0139fe61dc4c4653c263fef123215226809f61860dc314a9ad78511ef1743f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C13.1/s_1_2101.bcl":
        "323f6f407bdc013d74d73a71b8a2ef55942bdbbf9ada3bf6c5159b82432be328",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C14.1/s_1_1101.bcl":
        "c3293fb5a43df013221a5ed6ca62a1c88a28b52ac3d0287a3a0949482e562760",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C14.1/s_1_1201.bcl":
        "ac92fcfc68107b60ddaed777dc1af9376a5b9c1529786eaaab7c369bc9050c43",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C14.1/s_1_2101.bcl":
        "d86862a63cd413f90d7dc21bf7dcc043f3f0cefc3e140168ae1adff55310e178",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C15.1/s_1_1101.bcl":
        "f68e77569ac60965934d3ef7fbdd46b1a41e9a92323b2d74a6ae34b8bc63048e",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C15.1/s_1_1201.bcl":
        "d8558d7e046303285a9d6a4fb44a8c8f8d0078aa81c7d286b67c9a091feaae78",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C15.1/s_1_2101.bcl":
        "0f8068bc8bae041066a2c59d4284213a9100dadc5bbacae8bdeaf8ef541e5262",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C16.1/s_1_1101.bcl":
        "8e28b7714427ae0a487467e5b3267d301488ee29298f6c72d11c1aea7ddb403d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C16.1/s_1_1201.bcl":
        "b029ca10c3abad34cf8aeba8005b6a90d9ddaf81567ef2f601ae71ddf6eabfcd",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C16.1/s_1_2101.bcl":
        "da4e804fa85a9b777d4e6b0ae639c01991efec46a641f0afe5a54311c692552e",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C17.1/s_1_1101.bcl":
        "b925aeb352891167ba90cc24248ffcbac3f734510c15935b5cd3064333cf79fc",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C17.1/s_1_1201.bcl":
        "1fac4dbc538f8aaccf326d016031dd197d306ec851555cbddf59855245217cb9",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C17.1/s_1_2101.bcl":
        "ac6616367ec3e95d6b6450704b11c46dbe4b899b165a288576fc0334a68af2d1",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C18.1/s_1_1101.bcl":
        "ad7ad81afe53ba7c4c01ff7185eeb586f132d1e87f83caebb9715be2b09ce763",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C18.1/s_1_1201.bcl":
        "a1472ebf74a157183f766621baea5e8cb7ad01320fcad52a5d8060a34acb25ee",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C18.1/s_1_2101.bcl":
        "fe5933adad18ca91783fa25fe3bd6b8b1ab9580efd606ae65f3208169f682273",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C19.1/s_1_1101.bcl":
        "48823eccc0de4d55e35fdd6a9b70fe7b9e703cb85aacc1cebf09539e3dcc2c52",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C19.1/s_1_1201.bcl":
        "0c982fe16b671c8a3105ca8f33ab12f36590a3053bbba3c78f2cefcf0dd62b5f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C19.1/s_1_2101.bcl":
        "2449b9687e5dbae98632cdf07b81208a653cc6a8a7a8da71e7ae37f0058dc1ef",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C2.1/s_1_1101.bcl":
        "7fbbc0a2b94066f1c812f1113835f2d2e16ec30b271045653f4d61ace130ab47",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C2.1/s_1_1201.bcl":
        "0b4e8230b6ceb3c290b6bb8750a5dad98ff291936ba2de7d399bb7ae02dd86ac",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C2.1/s_1_2101.bcl":
        "b22343659d2a2c2ba1ec90b717ec500eec07e228576cbeecb626fbd8af481663",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C20.1/s_1_1101.bcl":
        "54097514b6c2cfc459b698bb801dc3f0eed7f9aeacd47005b03753d96c43d95c",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C20.1/s_1_1201.bcl":
        "1000695da6d838be6ab5d9b4990c72010dc72c41243cf81cc51d1dbab0149542",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C20.1/s_1_2101.bcl":
        "a931a706c9c210738313acc12a1b3b3b34e0017afbd628254d42a0856bac0487",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C21.1/s_1_1101.bcl":
        "fffb872b8d7168bd1b5ccfd96d0ed7c72a39b88274b021fd5f6fabc8a69cb4d7",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C21.1/s_1_1201.bcl":
        "f419314db0328da68de295161044a88a5b58d50118b3a070412bf45ae5721656",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C21.1/s_1_2101.bcl":
        "44bfafe8b00879a556c13ea0b665819c3b74bf9cd53ecd68b0e3fd3185bc60e0",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C22.1/s_1_1101.bcl":
        "cd26724ebea36006cbef532dffc53fe7de5b3ae5d76d01779d307290dd0a4334",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C22.1/s_1_1201.bcl":
        "c1b43319e25a2a470c806af0d74169116cd0379e0db61c1e66db68930ede79af",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C22.1/s_1_2101.bcl":
        "a4d7d754fc3a72680847344243ab10e3ca9ca9f124339a936b372d610e7e13be",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C23.1/s_1_1101.bcl":
        "cdbe0a434f0ea6efd06eba946230d465b841da98226c9d1e0d7567f48e42479b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C23.1/s_1_1201.bcl":
        "8dc3bb27ed01132ceed4ad6635611e3834e64af077ff02ac3677bd2a40be32c0",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C23.1/s_1_2101.bcl":
        "f6570892dd866a74971d32ec524ad8ead9971b65d980310b80e6a8e1e84676a0",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C24.1/s_1_1101.bcl":
        "45239420febbf9d19ad674c2456426341754abeaa38ec2bd512ea60998e27358",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C24.1/s_1_1201.bcl":
        "51130d512975127596e3cc281193032ab60f831b7eef97d49af2be1b3fdb76ee",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C24.1/s_1_2101.bcl":
        "6182bd3ece3a2e9dc05c1c21675bc6d2d491089b68cb1aec18f31b56fa262363",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C25.1/s_1_1101.bcl":
        "d7d08d4bf71a7a44fbc438f1ed9a675cf27fc5cf08ded11fea10ac1b47295aea",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C25.1/s_1_1201.bcl":
        "3313fd57fe9a05172948b9bebc51dba5b90534ba1c1972b497f13ea35d45fee3",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C25.1/s_1_2101.bcl":
        "2c8da784d203ff832e11bb17ed39667e1700b2840fa1253ceda9a26aa40e28da",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C26.1/s_1_1101.bcl":
        "1adc1b34f687033f9e10287855a45ce1672380b45263a539b9e65bb40f53a4b2",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C26.1/s_1_1201.bcl":
        "48ca8ff821d043e67b66dc7b0f678ab80297233e5aafbaf55b7eccd7000d876e",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C26.1/s_1_2101.bcl":
        "debc6e360a69fc587b7c944ff2306acc179cbdef5d4ed211327f254b02d4acf0",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C27.1/s_1_1101.bcl":
        "0bf592c4406c81997dbbde1eb234ff810a306604e727da43b6607776296cee10",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C27.1/s_1_1201.bcl":
        "38db16e3db1e20d1f14ec7e381e5525e892fcc582e446a82d79c1096e1b53baf",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C27.1/s_1_2101.bcl":
        "9cfacc537bee6a550f52fc648f202eed8d402e9421a97ccab09ce207b91c44dd",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C28.1/s_1_1101.bcl":
        "4e0fedd695b30bf5c9d0d6db208224f104af85536582b830444db6151b9ed809",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C28.1/s_1_1201.bcl":
        "d70ffd688ba28e573cfa3361f3a9cfd9d0042086da8b4b6bdac057f9d0aa569d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C28.1/s_1_2101.bcl":
        "8c18e7effd7bf677b1e782ca8803c53ac77fe486149a2ed7f55934893298498d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C29.1/s_1_1101.bcl":
        "aac47f57682343dbe274d4d2496eed675638a7c47d410f203f148aaf0f755230",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C29.1/s_1_1201.bcl":
        "5b54fe2fa2d29c8cbf90db5e7b71cc96c7df0e35b4f37dcef9f50bec8b505345",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C29.1/s_1_2101.bcl":
        "778f1b5c36605fc3d09d1c3828397e035325463a8d85545ce8fda2531628fd26",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C3.1/s_1_1101.bcl":
        "1b767ade3bfa659c4277842ea1814ac975eb9fbc5ab59eab02ebc0c91d86a6e9",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C3.1/s_1_1201.bcl":
        "a48e14a1e00decf73e0b2132cef2d774c0290abb83b5e67272893c81accd4996",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C3.1/s_1_2101.bcl":
        "6f87146bd5b276a3d5ad65c6c1b406e275a6ea478a35274a5ef7fb89fef933a8",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C30.1/s_1_1101.bcl":
        "0508d3f3ed3b3ee203adfe941aaa6ab9126b360525304456d5c3b5c472df921f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C30.1/s_1_1201.bcl":
        "14f71263fefef818b1ba18d1943eaaeec3d3272c914e3650e8bcaacda85e06cb",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C30.1/s_1_2101.bcl":
        "9640220b0cc34070c3d9d1af166340cc02bcfdc1af96e345896335755f0b2fae",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C31.1/s_1_1101.bcl":
        "f66440df5d7f2666695796a8c08faab5ea1190a1f9d1691b89d974d494803741",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C31.1/s_1_1201.bcl":
        "3a44ebd69ecc2e9a93cda6176a1cb13ded74abe80a4cf915fdf236d5b0858874",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C31.1/s_1_2101.bcl":
        "2b08ff26b4caf98e291e86c71589f851f90ba9092d13270a93aef4c502ec51c3",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C32.1/s_1_1101.bcl":
        "acd2c23816340dae3923da1d8464e6cdc9cfbae121b88805e5dc4fd32df5e5ed",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C32.1/s_1_1201.bcl":
        "e17588591148f0d3e86d4aa4cbb6fef51842b43338f6e688af1b9f323525c393",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C32.1/s_1_2101.bcl":
        "e7d5165eed512812a44f41b4154d8f1c26153378cf49342a2aaa40afee46949e",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C33.1/s_1_1101.bcl":
        "c99afaee82a52eb0fbc57a6a2c33b0d2bb4ba40aee2aa6c383d0e5c35065d6f8",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C33.1/s_1_1201.bcl":
        "094dc1a78be84cfe301400efaf950a1cd652f28bfd40f25e5a66e52fde762403",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C33.1/s_1_2101.bcl":
        "2bb7fa6aede66bd7ce355e158c7a1caa2deaf0c7a592c1e7711336cc68943465",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C34.1/s_1_1101.bcl":
        "0acdc0e664d06aabf0b8862a83f503ce06a6ada9b93b2df30437a48ba7f05649",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C34.1/s_1_1201.bcl":
        "c8ec689b33936aefab8b5935e9814676f748af687caeca7c4423e68195ef1246",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C34.1/s_1_2101.bcl":
        "ecd11e05b00482ee1be61e3122cc46c344ad463976b93fcc4f3bc8e74d179001",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C35.1/s_1_1101.bcl":
        "4c9747a690f1f32bfe13b5289f1cba72355619e823de2508d22bdcfb25a196c7",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C35.1/s_1_1201.bcl":
        "bf66f228bb9747620895bee9d0c118411b2e677412e50be6de99596c32c65003",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C35.1/s_1_2101.bcl":
        "66c13a95928752a8cacd1ddc169d76efd7de31f97a1e0dcc558c60594214f6a9",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C36.1/s_1_1101.bcl":
        "f3dc6d88f5f47a809592397a6240085c9b7d0d9838c17410536dd4b7927cb1d2",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C36.1/s_1_1201.bcl":
        "2edff7aa6f16b90327bad8a3f427ce889865dd657b6f9a43e965c45fd78d562b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C36.1/s_1_2101.bcl":
        "099642d6fc32e2a716c1a399dde3176ff172acdc86426120da17b117da3a3d8d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C37.1/s_1_1101.bcl":
        "6fdcf26980dfcdcc4e9e0c273f7ed01ec6d36bc62aa01ddb013d3855cd2b3bc3",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C37.1/s_1_1201.bcl":
        "1c61d27d456e07a5938ba070747995e48f313a0d72249fd25ce4a775c7998999",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C37.1/s_1_2101.bcl":
        "37ed18f573885e38145b08b8f09f28d7a9accf01133394ae96f2ddc5bdc857f0",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C38.1/s_1_1101.bcl":
        "ed7ff24347229503ccb0b7e588bb43e45ad0ad1fc1bc0bfc8a9c90348bfb5d97",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C38.1/s_1_1201.bcl":
        "4fda3d7010b34de14b3aa5a8b14df28df7932cb2d1c7c71dc6f19ad3052f6189",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C38.1/s_1_2101.bcl":
        "056ca54f0e634594de3c80130cab50a9ee53a9d9508a022b91066359c43583d3",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C39.1/s_1_1101.bcl":
        "9bf6bc64ad30371ae29255eab5ffa3c756d3133aaeaec69366b53a84bfda44a8",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C39.1/s_1_1201.bcl":
        "e037ceb515e15b885974e480bd7ccbcea06226d78851e0ba403d76c78c3aff6b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C39.1/s_1_2101.bcl":
        "937bbe3e07cdc0790ffab2f3d444934c5a2c44c76408daee3113a5b30ac54abe",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C4.1/s_1_1101.bcl":
        "9f08bc54c67af6bf16ae3aad101da304aec2e1e514fdade27518cdd34c99f257",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C4.1/s_1_1201.bcl":
        "4b47be845433a58e98d0040525e7c0a6c472ea6a6df575f023726d24b74c6a3f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C4.1/s_1_2101.bcl":
        "d958e43ccaae0eb38aec63ee6bcc9956e6600b1515297dbe84eeb9970ff26f62",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C40.1/s_1_1101.bcl":
        "ed3b73e068b0c42210bd60d4d9905554bad91f145b0e6e1baf2b75e927fe9465",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C40.1/s_1_1201.bcl":
        "8d90a589041dec4e4af0ac41d26b960e715c54bfa8da4ad9942de0839f3cb440",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C40.1/s_1_2101.bcl":
        "0b5b1833a40b94c248f978f8a46fec3e61d3ba14a4d45922e37c1645e1d3dd0d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C41.1/s_1_1101.bcl":
        "68c500ead0808e6bfb6b175a55619c4aebd76eadf5be663cbd3a5a725422ce6b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C41.1/s_1_1201.bcl":
        "219c2e3756a794ab2ec472ab41ec839d7f65267fe62179141e91f9067205d9d5",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C41.1/s_1_2101.bcl":
        "2c5ecc12412a01c85b1cf00a76f48a7b30c54210126fe3629fd589b1933cf7a9",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C42.1/s_1_1101.bcl":
        "ccea946ff70ebf96687fc05be205b2e893c892f687bc6b508a05199bccc22ce4",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C42.1/s_1_1201.bcl":
        "3ebdafb897e71dec0d91f84c22f22e4630d5e22fa355d0607cbe22d8a619b0bf",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C42.1/s_1_2101.bcl":
        "fa10a4c60f788a3a16257a00bd5b87ac959f0b481e8e9398a58bece49aaa68a8",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C43.1/s_1_1101.bcl":
        "dc56c636a8c8b73dc3432ef096cbeef82bead026cf9f5a012c66833592e77c26",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C43.1/s_1_1201.bcl":
        "cf314a7530e212f15d3351167aa05b0f67ffde7b8db24d09b01662e0bcaba204",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C43.1/s_1_2101.bcl":
        "866b31fdfb33cce708aadf6b080e03262f0272e9e850c589c2c9ee6b8fa39745",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C44.1/s_1_1101.bcl":
        "0c6673cb48340031f6c9098c596323161b1a3ae47c504da7dcbfe5dda1b5fe80",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C44.1/s_1_1201.bcl":
        "bf98ad14a52ba74a821d8133aa6ddfc931ad11056f91ed83a91eaf7dfac2c9b6",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C44.1/s_1_2101.bcl":
        "357d00aacaf3d8b3a8814761f551aebb72d3d9b0e09dc07e66115ff6bbcad0ad",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C45.1/s_1_1101.bcl":
        "90516c510cca2fa170753313ba360c43858a8703c20bf4d1603be72db14ec95f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C45.1/s_1_1201.bcl":
        "90b30ab8e6cd3dd09a395729be364b6822ef8d4b78cb7ef97985dd5fe4a9559f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C45.1/s_1_2101.bcl":
        "576fd7b065d04173fbb0ef112bdd546e95897767f5a14d796dddaf1db7ed51e3",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C46.1/s_1_1101.bcl":
        "cadff566d5ec904beaaca2c061b6ba6da7bd571e4ef342c9246c9bce7e6c887d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C46.1/s_1_1201.bcl":
        "d2d226d68f254f8e37a64a678d6532612b68bf419cb4453f5bc29cb54d17cd01",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C46.1/s_1_2101.bcl":
        "60f10aa554e02a35340307b8db5f471026c7880ad45174d63edf984564a7e05c",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C47.1/s_1_1101.bcl":
        "fe3deb1963df965ccebf5dbd1f571411146ef05875c750b9f0b14a5b2981400c",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C47.1/s_1_1201.bcl":
        "60760714d249d33de930b8a021fcd16bf1e193e356332ca5e463a7b066649c75",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C47.1/s_1_2101.bcl":
        "f068a01628a90f55dd80f4c485e2b7aeb39e4bbe5ae6b1d714464443cd903d45",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C48.1/s_1_1101.bcl":
        "f0884f6cbc9c0bc307f79b135a7f807210088b1eb97d1091a806bf0c9e46a508",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C48.1/s_1_1201.bcl":
        "f8a6c2f7913b78a49496771958cb9bd32f6fc45dfce58df49efee599d8fbeb7a",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C48.1/s_1_2101.bcl":
        "c73ab6288b3abe161018c10fbe7a285bc39d3b78205bf16f04f644d1eeb7f708",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C49.1/s_1_1101.bcl":
        "c0bb7e8517bb35942944cba4552eaaac1c560e2edd5baf77cc7d6fc3e066a185",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C49.1/s_1_1201.bcl":
        "62318e0a20bfd358f9115558bb503be20dedbc580584e77c276b916d9a0ad24e",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C49.1/s_1_2101.bcl":
        "9469b8cdba7fa526f3f5bcbc2ea14ee82593d556c24c897d3f49164268ffd39c",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C5.1/s_1_1101.bcl":
        "3194b473c6277bf0efd15c1d3f3181aef07c7683afa45a55cbae5b0c3e169fbc",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C5.1/s_1_1201.bcl":
        "4f2b5892bbf5f89a21d9b89db53c475ca67b0b31b67f663e425b588c8397d06c",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C5.1/s_1_2101.bcl":
        "a7a071cfe05a36dd3e36c506c5253f4de9464a01fef59074c4d29031d4619bf2",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C50.1/s_1_1101.bcl":
        "f38eea8ef852c3305aac5587b15f2ba3de629a9e68799780a78787b67d684dff",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C50.1/s_1_1201.bcl":
        "9a847b7bcc6372b3e9d918675e10e5d5cd4e415e1de1a66d37dedccfbcd3bf87",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C50.1/s_1_2101.bcl":
        "5cb1c62656c239190096a5e053ebb3408d07b46d0c7b117f2154fac3b5fa1b38",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C51.1/s_1_1101.bcl":
        "8f18bf80d877c09d979bbe90e4d284cf506595b56425cbd94f90981896c56b55",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C51.1/s_1_1201.bcl":
        "b3a2d9c2856a49ef41f06f20d429a8b58a12e83ea8a9b1985902d21d9c593540",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C51.1/s_1_2101.bcl":
        "fc30264c4d4e4a57c5e3bcdacfe0f0bc70d3f8b465b6c00a0020101dd56d219d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C52.1/s_1_1101.bcl":
        "6827e25c53fdb5c092edaaf7cf7b3ea9864ca0c80856226273c6e7ecf77d3643",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C52.1/s_1_1201.bcl":
        "6f40bda842bb0bc6ed43ac15fa15d7d5c82b3e409ff514b458a43b9b6387a96d",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C52.1/s_1_2101.bcl":
        "4b090b82cf96c8daaca3c1bed1a04fdb15e23d14aff9c31d0e83945d5b6a2546",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C53.1/s_1_1101.bcl":
        "7fabf8ea2a4b6b10db2d4a835a4f097996817047b196c531276f5e0177c31425",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C53.1/s_1_1201.bcl":
        "9d4f4ab15e1e6800140d002406f20813e6f35415723953f6320cef182c1141ab",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C53.1/s_1_2101.bcl":
        "8c2e39eff456a9cfa708e8bcd653c1012ba246432351102005104370c88b7889",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C54.1/s_1_1101.bcl":
        "59407b9fc2987812dc7c62bb41dad37aa25a0e56c5ac401b15870d10ab8c1cff",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C54.1/s_1_1201.bcl":
        "cab48ee5af97d4ca80648c21cf0a8d3766f30214a65933b7e08dd8c4f154ca00",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C54.1/s_1_2101.bcl":
        "4a7a9763d1ac4f1fdf56249c3a7606a56f51724fdb7ca02bc061c8d0ae47d214",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C55.1/s_1_1101.bcl":
        "c78c7be4fe3aa4b31a4ce2014bca733fc90e3f66eff75703b5cb5aaa96544d3f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C55.1/s_1_1201.bcl":
        "27a5c5dce74fd80f0beebd154c1b59e8b29a5e3a069c666f86ae1c4187b2085b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C55.1/s_1_2101.bcl":
        "0d7c614d200f2441a9334ea8892a80dcc83221932db267192f25ff9a378e479f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C56.1/s_1_1101.bcl":
        "5af2232efd7312a6301fc32c5b24e5e3833c643537c387c6372f2e6d4ac68a1b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C56.1/s_1_1201.bcl":
        "2316544a796822de2fdd0b57e59872066f3a7590e03e86e16288326cfce16516",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C56.1/s_1_2101.bcl":
        "52ce418b1bd3c3994fa83b83a5a65e07a789a275e590e5c549f478a5309348c9",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C57.1/s_1_1101.bcl":
        "8295e2542a540b1b01369e45300de9379abb1bf1b5a5c2b0b82ec9653ed54a99",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C57.1/s_1_1201.bcl":
        "0ad8ce80ee2a3f7bca9e1ef8f2a1845878b5c5c8aea81eeb953c4e74d5ec3b0a",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C57.1/s_1_2101.bcl":
        "a230fbed198afdb4fccc7ea6227da5aa78085a7b3435c3b222a2d7617ae2456b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C58.1/s_1_1101.bcl":
        "6a663c17e424cafab74f2b1025e185a7209f010a05b5d2347ed437e8c451b718",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C58.1/s_1_1201.bcl":
        "efdfe7ca20b37b6f3aadf35751efefc6f07c8dca16dd8d9cb17917e1c931ac13",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C58.1/s_1_2101.bcl":
        "effef84d1a4b29ed7e01cf3499f84d8f232907831f362d2a5af3157a2209c1ac",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C6.1/s_1_1101.bcl":
        "a604403d8fa38cf8c479019c2f8db2f3035805730190708b553aae35b1ba335f",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C6.1/s_1_1201.bcl":
        "5f3ab14e228f24ca6e821cf40bf80a7c6fd6cbc7f909cbf4d074bb2859fdf42b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C6.1/s_1_2101.bcl":
        "05883faa5d07217baae7375cdd64c62e1889dbba49e5289832902f68422d4692",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C7.1/s_1_1101.bcl":
        "e12860ef0952b087d077f6590a536524d280529a025c8a0b43b8592b58903efd",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C7.1/s_1_1201.bcl":
        "3906d167c1a57234268c579fb200a6ce009af365a00be67cd0338ea2cffaff9b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C7.1/s_1_2101.bcl":
        "6fb78cf1fb63cc2ef26b957f92315db1d869bceb0662696c25665b15e21e54a4",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C8.1/s_1_1101.bcl":
        "c362cfc7741ca03a8626dbb2923d92204939464b4f78a93e3b028502f749cd8e",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C8.1/s_1_1201.bcl":
        "1370f27d4ba32923b9c638a288af651c1f442cf5850273a6c73c0e1a08b59d6c",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C8.1/s_1_2101.bcl":
        "bab7ef7eb8d0e44ae8249528812a73b0745d43668acf0d57bfd6aa03b443913a",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C9.1/s_1_1101.bcl":
        "4e7b99363804d48921b55f635504f11b0b76ca5fd82e76b82d8c7106d1718e2b",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C9.1/s_1_1201.bcl":
        "158847441ced8d6263da21e2e67e3dc55ee8cf75f1318b1f6c1d289cf46114d9",
    "25T8B25T/Data/Intensities/BaseCalls/L001/C9.1/s_1_2101.bcl":
        "312536c6042ac03c55bf6ba3c9262444a303df80d7d386b7303f247c2cf99e36",
    "25T8B25T/Data/Intensities/BaseCalls/L001/s_1_1101.filter":
        "fad736f9c962026d75f841abfcab985baaf29076aa2170b704669fb10033eb28",
    "25T8B25T/Data/Intensities/BaseCalls/L001/s_1_1201.filter":
        "661f8d158f10114ba08f4043b47bd600c9815ecf0219504591c3cb25cec15de1",
    "25T8B25T/Data/Intensities/BaseCalls/L001/s_1_2101.filter":
        "3fe6cd26b18a7420cb8ef5bb7e293be15ef0404718fafd7054bda5142a12f75f",
    "25T8B25T/Data/Intensities/L001/s_1_1101.clocs":
        "49fa0a68dfd7f817f5ead8907472b6b52c6c94cc2a3e9dbe9dcc757ee7a1b1af",
    "25T8B25T/Data/Intensities/L001/s_1_1201.clocs":
        "e5423c163c89894ada4a6f3b9f2c4caf93be8b54a0e1165d93fba67e8ccbd9ac",
    "25T8B25T/Data/Intensities/L001/s_1_2101.clocs":
        "c6995ece69cde486cd20b6f3b5556d5062677cf0b674a85e24af1e9045025167",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C1.1/s_1_1101.bcl":
        "81ac4054125231dc421084b0065d459643a7aefc6f2e582874bff5d7809e56c2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C10.1/s_1_1101.bcl":
        "3974920265ad741c5a3aa62b131c6e842d4d7dd30c3d1b120606bd83dd7ae627",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C11.1/s_1_1101.bcl":
        "38a341d80aa927738769330bfcb5c487c4643c6991449d10eaecb491268f2084",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C12.1/s_1_1101.bcl":
        "76059fd4d55330f88b9842ed04b226efcdbcc2b793202ed42af603040e954cc6",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C13.1/s_1_1101.bcl":
        "652ad9bcef90cf6b7ef5889f6a9aaab5786d2ea96d80315edadb82b451f1ce41",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C14.1/s_1_1101.bcl":
        "3ce16f37871462d0f5c934e6cdad49b12daa0cb7a68d2a9179eb7fd8f840efc3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C15.1/s_1_1101.bcl":
        "52e7a35d1b39654f593ee35750ad58dd6214b9406bb152e9c54c47c3f2d05920",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C16.1/s_1_1101.bcl":
        "32a909f0bdc1511ac43c4cf641b2203484353caee1128983a48d1b330b9d95c3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C17.1/s_1_1101.bcl":
        "9d343a7762412404ee043571f13f57e737b8cd48723b4120fdc5c89aa9d96b8b",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C18.1/s_1_1101.bcl":
        "40713a332736189d0e5309e8809fa0fe5f8b2a150611ca46c91fe21f0a4c2f7a",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C19.1/s_1_1101.bcl":
        "4f91ae5f0a30c34ae2af166551ec7e0b0ea0c240078c1c86cc7c39f548618f18",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C2.1/s_1_1101.bcl":
        "0b355a889dd4defad6293ea7fa4a222b15cecb1312c300a705fe19f72a62bb19",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C20.1/s_1_1101.bcl":
        "7860d3bc7a85580bd49b2315988143f59790267e910b10d25af7aae8b7969ebd",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C21.1/s_1_1101.bcl":
        "1d4af8f99d9b4b2295bef000b0ec688f73f92a894462fb09438c66528e819c55",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C22.1/s_1_1101.bcl":
        "ef3da981f0f12f7c5a5089a49465fcf3caa40b6bc7ac24c1e25562beeb6fd38f",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C23.1/s_1_1101.bcl":
        "75806f6de9d2fc6886ea40c4ad517c51314bd5ef1184033e28c0db85c973c05a",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C24.1/s_1_1101.bcl":
        "7f6eef0cf7ff869510e83d1f9722606255f6a32a08516832ef1376c7505bac04",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C25.1/s_1_1101.bcl":
        "9e6f4e5ee040dc3f15ac82950d45cbb43d3974fe550ad82bf72caa25ee817683",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C26.1/s_1_1101.bcl":
        "72050fdc4eafa4d8dba8bb56236142c46a03014306f91935fd679ac603ad5d59",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C27.1/s_1_1101.bcl":
        "a3beac44cf0af03c7f958df97f35802ca8071f948a22ebe8537f45cdf3a27d97",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C28.1/s_1_1101.bcl":
        "da6990be5fe86ba23583e9dddbd9ce11f50b67c1545b4f25bbd5705cf3fcd66e",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C29.1/s_1_1101.bcl":
        "8d3a11134da35b7543c249c7d7f51d85f166ceb416a624c70e582c07d663cba0",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C3.1/s_1_1101.bcl":
        "6e42891a8754b5445246e717af9a64a980e6757d2542b7ebb05992a8848c1fb3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C30.1/s_1_1101.bcl":
        "acf59a678b909960cb9fcbc16f8984cdabc13c03cfa6bb75209df96d33346031",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C31.1/s_1_1101.bcl":
        "cd7640ce316bfc183443790c54479d4613dd1a02f6c67a5265a709f5418993b7",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C32.1/s_1_1101.bcl":
        "83a1c162b4c31d7edd0da873101c69c31a82ba4a6496faa1f34e80c4e884bd43",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C33.1/s_1_1101.bcl":
        "2eac2b9c3768becca00a62a52748de57e921119e68a2a443b79c6d5a9df45da2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C34.1/s_1_1101.bcl":
        "a5ed122321d097282ec32d48465b85c255806e57667c25180e245274ceef3a14",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C35.1/s_1_1101.bcl":
        "363ad92e4bcfaf17c3da44c1d433852de7beb533f28bc279677feb5489a8146c",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C36.1/s_1_1101.bcl":
        "dff8642e073d0c94bdb15a01732ab696d80324e4888680ea09f1ed916d74edab",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C37.1/s_1_1101.bcl":
        "2a68d18fbf4bcf5724ffcd879217f7efe1b63d419f42ac01249be83cf34deb56",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C38.1/s_1_1101.bcl":
        "892e52e859d656faf472ba1f6314e8d76154e7a79abb51308dbe27f1602a59e1",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C39.1/s_1_1101.bcl":
        "cc0b54ed258f25f68b02de556413d72f3316cefeb8be753687d4fa49fd791e71",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C4.1/s_1_1101.bcl":
        "8b4f54d966ea3a7d7680a8c63bd40fe931510d8937565c903adaccc73b15f3b5",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C40.1/s_1_1101.bcl":
        "623ac87020eb398e67f3cd3cc601f39941a4f931bdabd707fc87f01feeb582f2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C41.1/s_1_1101.bcl":
        "d8d80c618520ae476141b4ecf7efb4bf038db1a469bb200292ceb116aaea55b3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C42.1/s_1_1101.bcl":
        "b42c7a4cbfaf59cad537be601cf4e00db16a79154a58a70e6eb9bf472ddcf9f5",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C43.1/s_1_1101.bcl":
        "37070a0d7bff5a28df74cbca3ae8b4852327e07d65fd2665a58e083e3879e851",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C44.1/s_1_1101.bcl":
        "c617d5d6d33df0e3e7f0e0542eb85371c5a6e190aef32fe2f236e0aec48b0456",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C45.1/s_1_1101.bcl":
        "7d751227fdee1bcf164d5a67184bb7b73b18ebc99b24c9d08e74d3c3adc1c926",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C46.1/s_1_1101.bcl":
        "954930125b0eeec27fd729fc1609edf3b30c498886bb493b6dce852efd51b72f",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C47.1/s_1_1101.bcl":
        "e95659ba0ad74b41cc8dac2a79d0ff8fc24faf1b66e23e743ca0daab29de886e",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C48.1/s_1_1101.bcl":
        "265c0d1f0f6818c999ddaa54f4e335236b79003c204133d432544a03b53ef778",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C49.1/s_1_1101.bcl":
        "2756fa9a86cfb13422aa63bee7abea2ae7edd2e54379bd05a17ea9f168899700",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C5.1/s_1_1101.bcl":
        "650ec7f2197879a946412b458e291cf3a29b0eb4c7cbbb3b9b436b79da1a5308",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C50.1/s_1_1101.bcl":
        "c3b12c95e423caeb959a683500a81f54aada9af2455c8836a1b4ff6400084c6a",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C51.1/s_1_1101.bcl":
        "9a58b0d6f0191a0fd0cd157ebe4dfb632c847ab9f47abb59cd9885d35b986809",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C52.1/s_1_1101.bcl":
        "8868c60f4d5cb9752b9105e616a826d5ec2f8a2ac02ad8d9fb01e60bd62a53d4",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C53.1/s_1_1101.bcl":
        "b807a5a2b5b36330bd69a3449cf1fa40aaeaebaaf3b77d06212da4f14ebea8e1",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C54.1/s_1_1101.bcl":
        "939bdc0e405717f029b82d196f52a9e463d274eaff919018a9801d5972001825",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C55.1/s_1_1101.bcl":
        "89bf1a316a89e292dae7117ebe96113e353f39cb613a58cabb1c4d63bbb49535",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C56.1/s_1_1101.bcl":
        "8fba81e1c60fcaae73dd3045b1d5a4fa5f3d6483633f423a379cdf236abee6da",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C57.1/s_1_1101.bcl":
        "9864152a77dfa7c376ca03d7a2cc2dc457f3d036aea3631fc0571b44da478095",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C58.1/s_1_1101.bcl":
        "099ee14ec16a086dc0ab50398b34710abebf871d7006349cd49bcc61715201b2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C59.1/s_1_1101.bcl":
        "cf7f65d265f4a7eac430ec246247ff77b93de4240ab29ae5a7e9f8874ab56ae0",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C6.1/s_1_1101.bcl":
        "84b7279090f5b4301fd2e1462332ca1c50f2e3af7f32547fbeaa1cf84460e03f",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C60.1/s_1_1101.bcl":
        "0b47ef891e0f60d3cd934ba6e6fa6e7828418148cbc750ebd34d023bbf94124b",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C61.1/s_1_1101.bcl":
        "721eeb352f2f2b1ff1bf7bdaeaebd9900c32fe4a097459a8c99490967d5d5fc5",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C62.1/s_1_1101.bcl":
        "7a687c033cb5346dffdcbe758451daa4c9ccffcfb7f032a1c1c671173ef739db",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C63.1/s_1_1101.bcl":
        "a1721056c3823af020c0e6b1d634b362a312b044967b9326b09eca96d371be81",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C64.1/s_1_1101.bcl":
        "2a39722ece5bcde3b981aa43192250110af8eb19efe68c96033099052a746851",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C65.1/s_1_1101.bcl":
        "9063051a45ef236d1970b98d5d8ed32bfb1ffcf98c305ed4cd7b2aaa80db2e62",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C66.1/s_1_1101.bcl":
        "426bb3e15ae92b2137f50aff235459c309972c26825638eeb7e8b84a4e473cce",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C7.1/s_1_1101.bcl":
        "cf172c3e8c6fdad61d65c2417a85fd5b01b4cb2838a0b9b8c1a316fdeb25ef78",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C8.1/s_1_1101.bcl":
        "7219c8ba66d455f3267017cddbc19771a87460b9b02db6939e3cebd762f45728",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/C9.1/s_1_1101.bcl":
        "b08c99a8528457ca9cfb7a9889750dec30e82c4d6f2e616a7d02167912945214",
    "25T8B8B25T/Data/Intensities/BaseCalls/L001/s_1_1101.filter":
        "45d4b6cb5a3925e49e8982bc462b326eed5f6330302dc2cd1e34a8ce0b0bcbf9",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C1.1/s_2_1201.bcl":
        "81ac4054125231dc421084b0065d459643a7aefc6f2e582874bff5d7809e56c2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C10.1/s_2_1201.bcl":
        "3974920265ad741c5a3aa62b131c6e842d4d7dd30c3d1b120606bd83dd7ae627",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C11.1/s_2_1201.bcl":
        "38a341d80aa927738769330bfcb5c487c4643c6991449d10eaecb491268f2084",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C12.1/s_2_1201.bcl":
        "76059fd4d55330f88b9842ed04b226efcdbcc2b793202ed42af603040e954cc6",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C13.1/s_2_1201.bcl":
        "652ad9bcef90cf6b7ef5889f6a9aaab5786d2ea96d80315edadb82b451f1ce41",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C14.1/s_2_1201.bcl":
        "3ce16f37871462d0f5c934e6cdad49b12daa0cb7a68d2a9179eb7fd8f840efc3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C15.1/s_2_1201.bcl":
        "52e7a35d1b39654f593ee35750ad58dd6214b9406bb152e9c54c47c3f2d05920",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C16.1/s_2_1201.bcl":
        "32a909f0bdc1511ac43c4cf641b2203484353caee1128983a48d1b330b9d95c3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C17.1/s_2_1201.bcl":
        "9d343a7762412404ee043571f13f57e737b8cd48723b4120fdc5c89aa9d96b8b",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C18.1/s_2_1201.bcl":
        "40713a332736189d0e5309e8809fa0fe5f8b2a150611ca46c91fe21f0a4c2f7a",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C19.1/s_2_1201.bcl":
        "4f91ae5f0a30c34ae2af166551ec7e0b0ea0c240078c1c86cc7c39f548618f18",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C2.1/s_2_1201.bcl":
        "0b355a889dd4defad6293ea7fa4a222b15cecb1312c300a705fe19f72a62bb19",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C20.1/s_2_1201.bcl":
        "7860d3bc7a85580bd49b2315988143f59790267e910b10d25af7aae8b7969ebd",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C21.1/s_2_1201.bcl":
        "1d4af8f99d9b4b2295bef000b0ec688f73f92a894462fb09438c66528e819c55",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C22.1/s_2_1201.bcl":
        "ef3da981f0f12f7c5a5089a49465fcf3caa40b6bc7ac24c1e25562beeb6fd38f",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C23.1/s_2_1201.bcl":
        "75806f6de9d2fc6886ea40c4ad517c51314bd5ef1184033e28c0db85c973c05a",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C24.1/s_2_1201.bcl":
        "7f6eef0cf7ff869510e83d1f9722606255f6a32a08516832ef1376c7505bac04",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C25.1/s_2_1201.bcl":
        "9e6f4e5ee040dc3f15ac82950d45cbb43d3974fe550ad82bf72caa25ee817683",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C26.1/s_2_1201.bcl":
        "72050fdc4eafa4d8dba8bb56236142c46a03014306f91935fd679ac603ad5d59",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C27.1/s_2_1201.bcl":
        "a3beac44cf0af03c7f958df97f35802ca8071f948a22ebe8537f45cdf3a27d97",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C28.1/s_2_1201.bcl":
        "da6990be5fe86ba23583e9dddbd9ce11f50b67c1545b4f25bbd5705cf3fcd66e",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C29.1/s_2_1201.bcl":
        "8d3a11134da35b7543c249c7d7f51d85f166ceb416a624c70e582c07d663cba0",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C3.1/s_2_1201.bcl":
        "6e42891a8754b5445246e717af9a64a980e6757d2542b7ebb05992a8848c1fb3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C30.1/s_2_1201.bcl":
        "acf59a678b909960cb9fcbc16f8984cdabc13c03cfa6bb75209df96d33346031",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C31.1/s_2_1201.bcl":
        "cd7640ce316bfc183443790c54479d4613dd1a02f6c67a5265a709f5418993b7",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C32.1/s_2_1201.bcl":
        "83a1c162b4c31d7edd0da873101c69c31a82ba4a6496faa1f34e80c4e884bd43",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C33.1/s_2_1201.bcl":
        "2eac2b9c3768becca00a62a52748de57e921119e68a2a443b79c6d5a9df45da2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C34.1/s_2_1201.bcl":
        "a5ed122321d097282ec32d48465b85c255806e57667c25180e245274ceef3a14",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C35.1/s_2_1201.bcl":
        "363ad92e4bcfaf17c3da44c1d433852de7beb533f28bc279677feb5489a8146c",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C36.1/s_2_1201.bcl":
        "dff8642e073d0c94bdb15a01732ab696d80324e4888680ea09f1ed916d74edab",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C37.1/s_2_1201.bcl":
        "2a68d18fbf4bcf5724ffcd879217f7efe1b63d419f42ac01249be83cf34deb56",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C38.1/s_2_1201.bcl":
        "892e52e859d656faf472ba1f6314e8d76154e7a79abb51308dbe27f1602a59e1",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C39.1/s_2_1201.bcl":
        "cc0b54ed258f25f68b02de556413d72f3316cefeb8be753687d4fa49fd791e71",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C4.1/s_2_1201.bcl":
        "8b4f54d966ea3a7d7680a8c63bd40fe931510d8937565c903adaccc73b15f3b5",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C40.1/s_2_1201.bcl":
        "623ac87020eb398e67f3cd3cc601f39941a4f931bdabd707fc87f01feeb582f2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C41.1/s_2_1201.bcl":
        "d8d80c618520ae476141b4ecf7efb4bf038db1a469bb200292ceb116aaea55b3",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C42.1/s_2_1201.bcl":
        "b42c7a4cbfaf59cad537be601cf4e00db16a79154a58a70e6eb9bf472ddcf9f5",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C43.1/s_2_1201.bcl":
        "37070a0d7bff5a28df74cbca3ae8b4852327e07d65fd2665a58e083e3879e851",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C44.1/s_2_1201.bcl":
        "c617d5d6d33df0e3e7f0e0542eb85371c5a6e190aef32fe2f236e0aec48b0456",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C45.1/s_2_1201.bcl":
        "7d751227fdee1bcf164d5a67184bb7b73b18ebc99b24c9d08e74d3c3adc1c926",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C46.1/s_2_1201.bcl":
        "954930125b0eeec27fd729fc1609edf3b30c498886bb493b6dce852efd51b72f",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C47.1/s_2_1201.bcl":
        "e95659ba0ad74b41cc8dac2a79d0ff8fc24faf1b66e23e743ca0daab29de886e",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C48.1/s_2_1201.bcl":
        "265c0d1f0f6818c999ddaa54f4e335236b79003c204133d432544a03b53ef778",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C49.1/s_2_1201.bcl":
        "2756fa9a86cfb13422aa63bee7abea2ae7edd2e54379bd05a17ea9f168899700",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C5.1/s_2_1201.bcl":
        "650ec7f2197879a946412b458e291cf3a29b0eb4c7cbbb3b9b436b79da1a5308",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C50.1/s_2_1201.bcl":
        "c3b12c95e423caeb959a683500a81f54aada9af2455c8836a1b4ff6400084c6a",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C51.1/s_2_1201.bcl":
        "9a58b0d6f0191a0fd0cd157ebe4dfb632c847ab9f47abb59cd9885d35b986809",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C52.1/s_2_1201.bcl":
        "8868c60f4d5cb9752b9105e616a826d5ec2f8a2ac02ad8d9fb01e60bd62a53d4",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C53.1/s_2_1201.bcl":
        "b807a5a2b5b36330bd69a3449cf1fa40aaeaebaaf3b77d06212da4f14ebea8e1",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C54.1/s_2_1201.bcl":
        "939bdc0e405717f029b82d196f52a9e463d274eaff919018a9801d5972001825",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C55.1/s_2_1201.bcl":
        "89bf1a316a89e292dae7117ebe96113e353f39cb613a58cabb1c4d63bbb49535",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C56.1/s_2_1201.bcl":
        "8fba81e1c60fcaae73dd3045b1d5a4fa5f3d6483633f423a379cdf236abee6da",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C57.1/s_2_1201.bcl":
        "9864152a77dfa7c376ca03d7a2cc2dc457f3d036aea3631fc0571b44da478095",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C58.1/s_2_1201.bcl":
        "099ee14ec16a086dc0ab50398b34710abebf871d7006349cd49bcc61715201b2",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C59.1/s_2_1201.bcl":
        "cf7f65d265f4a7eac430ec246247ff77b93de4240ab29ae5a7e9f8874ab56ae0",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C6.1/s_2_1201.bcl":
        "84b7279090f5b4301fd2e1462332ca1c50f2e3af7f32547fbeaa1cf84460e03f",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C60.1/s_2_1201.bcl":
        "0b47ef891e0f60d3cd934ba6e6fa6e7828418148cbc750ebd34d023bbf94124b",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C61.1/s_2_1201.bcl":
        "721eeb352f2f2b1ff1bf7bdaeaebd9900c32fe4a097459a8c99490967d5d5fc5",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C62.1/s_2_1201.bcl":
        "7a687c033cb5346dffdcbe758451daa4c9ccffcfb7f032a1c1c671173ef739db",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C63.1/s_2_1201.bcl":
        "a1721056c3823af020c0e6b1d634b362a312b044967b9326b09eca96d371be81",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C64.1/s_2_1201.bcl":
        "2a39722ece5bcde3b981aa43192250110af8eb19efe68c96033099052a746851",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C65.1/s_2_1201.bcl":
        "9063051a45ef236d1970b98d5d8ed32bfb1ffcf98c305ed4cd7b2aaa80db2e62",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C66.1/s_2_1201.bcl":
        "426bb3e15ae92b2137f50aff235459c309972c26825638eeb7e8b84a4e473cce",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C7.1/s_2_1201.bcl":
        "cf172c3e8c6fdad61d65c2417a85fd5b01b4cb2838a0b9b8c1a316fdeb25ef78",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C8.1/s_2_1201.bcl":
        "7219c8ba66d455f3267017cddbc19771a87460b9b02db6939e3cebd762f45728",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/C9.1/s_2_1201.bcl":
        "b08c99a8528457ca9cfb7a9889750dec30e82c4d6f2e616a7d02167912945214",
    "25T8B8B25T/Data/Intensities/BaseCalls/L002/s_2_1201.filter":
        "45d4b6cb5a3925e49e8982bc462b326eed5f6330302dc2cd1e34a8ce0b0bcbf9",
    "25T8B8B25T/Data/Intensities/L001/s_1_1101.locs":
        "0c992de9987888fe0c15e9cd8467df12416b83f576400321795e8e1bfe9fcffa",
    "25T8B8B25T/Data/Intensities/L002/s_2_1201.locs":
        "0c992de9987888fe0c15e9cd8467df12416b83f576400321795e8e1bfe9fcffa",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C1.1/s_1_1101.bcl.gz":
        "153dee4bace93b7afdc85a9ebbcf84bf64e8e73345727c71c684892857d127bb",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C1.1/s_1_1102.bcl.gz":
        "16f34c68ab3e4392c9ae390ec94fc2202de2bae7c98af001f6930dcbbeac8362",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C10.1/s_1_1101.bcl.gz":
        "e5ea9c29dfed79da30212a7f76f36c554317be9a7a4295db1b8222e9b45b441b",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C10.1/s_1_1102.bcl.gz":
        "c102f7f6d5e5a6f25cba79413a9e1c710d102c5e46723b122b465f245824429d",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C11.1/s_1_1101.bcl.gz":
        "945a2d7642d134ecf4773dd848f0e02be6978ce77887928a46a38ee36326d94a",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C11.1/s_1_1102.bcl.gz":
        "f487853bfa5071a7d87a2a3e6c9946f92afba5d69f086635523a50a30a56602a",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C12.1/s_1_1101.bcl.gz":
        "b085dcb498fa77f7c3bc7f11acb84894225fcef9fba2ccd7320109e0c1384c16",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C12.1/s_1_1102.bcl.gz":
        "9147d213033a78711e347ef96ffe5d3f72d753be1c06c19496ff3da3a4c23011",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C13.1/s_1_1101.bcl.gz":
        "a400b194efc88534c761ec6cb43a0f5af12b800d085d42f0586b1d259f891b31",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C13.1/s_1_1102.bcl.gz":
        "a805ba84baba91ab546b29989e757c4ee7db5014e07e14146a72fb49bb9965b5",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C14.1/s_1_1101.bcl.gz":
        "966f1fa98a81fcdf73443f3b0beaac20e76c5514706c14628f4da899babaf712",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C14.1/s_1_1102.bcl.gz":
        "1cfaf08280acd80623395dd18d073b4af32c4c46fa8ab67cdc6bf9de363b491d",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C15.1/s_1_1101.bcl.gz":
        "3703c4a66d81f9832c6e2b00e4b795589f5a1ca20dbdbbe8f2562c3b1d879787",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C15.1/s_1_1102.bcl.gz":
        "0683b68330ae1a268029a1b354bd638c71b97022fe3c158a818fc7b312ed158a",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C16.1/s_1_1101.bcl.gz":
        "4282e66d4478d2f103bd285c4c9b71b2a723d61dc1f8f7a2d09c3d59ae45abd8",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C16.1/s_1_1102.bcl.gz":
        "4e3ad4dfe7a6457da9b4c09340c4319a5b892bd2bb3349f6a1026959222a0ea0",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C17.1/s_1_1101.bcl.gz":
        "0143948647148b240b3b45e70457bbbd0ec2b93cea7e3934a257ff47bb45a27a",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C17.1/s_1_1102.bcl.gz":
        "c33300c13e702a1bce5d461e8f43de57265fe2b9de4ba3dcf7d16c566571f616",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C18.1/s_1_1101.bcl.gz":
        "5e85f5b4afa3f4d2d528c26941aa5f29d917a3eec48a3431d8b806d5394481e5",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C18.1/s_1_1102.bcl.gz":
        "378552667b250804e239d1c4d05d58e54e82fb9f3f641184b360f6aa77b5c727",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C19.1/s_1_1101.bcl.gz":
        "282e8ef61abf178f20f7823959f4af0dd1c3576863b7d8bd04d4d6fb1d15eed3",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C19.1/s_1_1102.bcl.gz":
        "f52eabda299034e97660ffc619a1efa2f4d2a77632d715c0565038249da22d27",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C2.1/s_1_1101.bcl.gz":
        "256958e6c958f966636b43ee66d6e8a7997728633f46d12dbc1dab5c39dd86ac",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C2.1/s_1_1102.bcl.gz":
        "335c7553db6d87496e398ca95caadc0d23aef3161fc9452f7daa93fcda89a745",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C20.1/s_1_1101.bcl.gz":
        "f2553a74c127829f671b48f039897d63ba7c181cc78b67f50eee46c35d5bacf0",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C20.1/s_1_1102.bcl.gz":
        "d761829def0930b87a04c75709af43f3ee4f7c1cc875372a2a11f5643b401db6",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C21.1/s_1_1101.bcl.gz":
        "7daa8716248d53d19d1ee54f487021dd6a83a968dd287fdfd79fb5c8a5628497",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C21.1/s_1_1102.bcl.gz":
        "ed0b21d6a392134d3885be677929e80299b9cadc3c1736ce0bd1609cc22518ab",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C22.1/s_1_1101.bcl.gz":
        "76caf35e20490231793d2886111ef28fc2514b9046ed6bfd9669d819ac818d28",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C22.1/s_1_1102.bcl.gz":
        "11bc7a9c5ee5cac258e4fcd0b7a34510b8e1f2427ad682c53f03371d3e2f2572",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C23.1/s_1_1101.bcl.gz":
        "f19eacf8a88a512b6b1c496ab74badaf431fbe0431dd36c99c3415e64309edfd",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C23.1/s_1_1102.bcl.gz":
        "3ee47c44fbb32638834d722acde9f24e7b38eb199fd93b02ecc340513bc2900e",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C24.1/s_1_1101.bcl.gz":
        "5c70f08d57d23a570c50bc66c7de46ac9d9fd406c429ed17a50bae6b224f5a0f",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C24.1/s_1_1102.bcl.gz":
        "05ef81042b6715a67ecbe82339bc4246f2eb2858159d03ace14ea151d8eb831c",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C25.1/s_1_1101.bcl.gz":
        "a8b6ae1463c79e98b25194df2706d1380bc188af89b74b9d6f7ba3401947ed25",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C25.1/s_1_1102.bcl.gz":
        "44ed68e8f0bf3ac84e3fb1afe5fc3dd167cd3898bbab82ee99e183fe73cbb361",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C26.1/s_1_1101.bcl.gz":
        "268cba639332acf8d505554fa7ab4a356ffb2f5d677b31c8fc779af02ccc86af",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C26.1/s_1_1102.bcl.gz":
        "2f713428bce15ccf31427bf16ec46f1bedfac4e61632878865443db390313fb5",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C27.1/s_1_1101.bcl.gz":
        "9e07079bc7bbd486ca8a0c997074b57148d80833b2dc7a8ebec492c1a5e20d88",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C27.1/s_1_1102.bcl.gz":
        "660bf17f2e38dfd826fd74e9992a75ab10cc05a30329882ff8aeadc610b7fe34",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C28.1/s_1_1101.bcl.gz":
        "7f578722350195f6375aa90e1c2d389edc5c5225d246cbd43755c2253775c971",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C28.1/s_1_1102.bcl.gz":
        "09281a983017ec791efd0d252057c55af62a30e0fc6a7dd58af758ff18717e05",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C29.1/s_1_1101.bcl.gz":
        "a2ab9f7ddaf233ce3eefb92fe44f0938f882a82d9e7ec997627faeee173b41d4",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C29.1/s_1_1102.bcl.gz":
        "644886a9dc6d4841a26e0665d6d3db9e75a0bca2640b5df2d2f1c757aeba3783",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C3.1/s_1_1101.bcl.gz":
        "8959757667b065d11faff37aa0c1e85b74cdcc8a1b483b3511a674d5cf1c90f8",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C3.1/s_1_1102.bcl.gz":
        "f1c871ec0b669d9d619513f410efce65cde08de84c91176e6c881df2c8ca35e8",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C30.1/s_1_1101.bcl.gz":
        "d5d115a6d5dad8784e540522d93ba13bce722263fc4831e01d190623b80c5cbc",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C30.1/s_1_1102.bcl.gz":
        "33452fc86acaafd316c0cc1e488e8a7e5b8997cd9dc90a32fc85a6d47268c5a8",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C31.1/s_1_1101.bcl.gz":
        "1021be3602f5b1c124f83c73479ebefcf1005148c138beb682a218400e47222e",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C31.1/s_1_1102.bcl.gz":
        "efac39db7b88fab0b3d5ac615d7eba52221c422c027838774f380991ad02dc26",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C32.1/s_1_1101.bcl.gz":
        "83acacef1a5d2a0cc429c0b73be942d200feac299bfe96847a64a9973bdd1d1e",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C32.1/s_1_1102.bcl.gz":
        "41b243dcaff85cbd2c3b05c1b6d06ed5edfb52168d4acfe1d6dc13c538d2309a",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C33.1/s_1_1101.bcl.gz":
        "42dae741cb9dd860a11719922f624b715dc39a0c26bef1bea5daeda996eac953",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C33.1/s_1_1102.bcl.gz":
        "d11b00188f986c1224d9071ce3458f1a438ecebb6dce99e436f15be8859b324c",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C34.1/s_1_1101.bcl.gz":
        "55aa4c54ca7e0cc4014a3f71102478c4f7f298cfe19f6e273730b1af1d605152",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C34.1/s_1_1102.bcl.gz":
        "61b102ca0ec43b068d18b24ab66c6b8972e5b82b8f140d04343e0c2ecee09795",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C35.1/s_1_1101.bcl.gz":
        "edc5066c21c022cb836db58f91e4e6419d49aa329ad57463bafa4456a0c0c0bd",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C35.1/s_1_1102.bcl.gz":
        "225fa8cf7a611788c6fd39e7cbf19ed59cd5acab430c53df61358edd55664c6f",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C36.1/s_1_1101.bcl.gz":
        "fe8d2c013ee6c64f1bdc174ab18097cf1e0c229909db99cedb465af7448f3303",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C36.1/s_1_1102.bcl.gz":
        "9236f3cb0da15624f68d05dd0f8aa156b9e45edda0e120affa1fc8d08740ea48",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C37.1/s_1_1101.bcl.gz":
        "2c1365d65384f09355192675e2538b8ba19f3d1233efce37259ab7a0dc67d391",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C37.1/s_1_1102.bcl.gz":
        "8bb1402e08e8d2ca79caca21bbabb9edce72c3faf58525077a252abf2222847c",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C38.1/s_1_1101.bcl.gz":
        "57c4e534a2e63176dce05ed2c8a1cbe724738fa9a9fa7b2876bd6ffc3028d52a",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C38.1/s_1_1102.bcl.gz":
        "85d35633d23473287cd03f7538dd92c1546676b37859faf7e0f9ed84f7670d60",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C39.1/s_1_1101.bcl.gz":
        "a772c7efaa256d730f87a52becb8a5d4bbbe94c50aafd34bc7e74e7b3a8671d6",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C39.1/s_1_1102.bcl.gz":
        "6e23f87780b44f8036aefcf43ffb5e7f5b99bbec774cd688452f1235edf64970",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C4.1/s_1_1101.bcl.gz":
        "64cf1424e7e0036bebab97e57bffc9b69305ec88592a58a999991c96bfaaa4f3",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C4.1/s_1_1102.bcl.gz":
        "7e777da4171d179b3c0dd4742d54a916f3b6e2567ec1a1383bb6d547567b4f53",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C40.1/s_1_1101.bcl.gz":
        "cd792b3c65f757350124646ff92e45b4e5e533d07bf527c8c699d924eb3ca003",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C40.1/s_1_1102.bcl.gz":
        "6330e130b12df64355697c295be2fcaa67df5587795a3617f51e8aaa464e8dd4",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C41.1/s_1_1101.bcl.gz":
        "d5ab21ea1719194c979b374412834153328d3e7357fdd8b45714a2ac5a24d8df",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C41.1/s_1_1102.bcl.gz":
        "372de9037d86e7443af0c619c11064a4af573443db2d4db30163b84025b225cf",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C42.1/s_1_1101.bcl.gz":
        "8e8578eab526b9665a4263d412d2ab12faae876ba01a7e906f0842e35a580fe9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C42.1/s_1_1102.bcl.gz":
        "4bab02be6b5f040c9f95b5467c1d3acfdbd46059ac8c53fe80b364f1a7a6b161",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C43.1/s_1_1101.bcl.gz":
        "021f6942477c39e5b4b91d71ee7c69fb74589c497a4ed147dfbdb24f02776a6a",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C43.1/s_1_1102.bcl.gz":
        "bc98ca8c14b9c41a4310b0fe37cbb7f1dc496bd554504002d6f45830c8a6d45f",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C44.1/s_1_1101.bcl.gz":
        "2d8983ba8c5debb35546dffb0c0db095f4d56655f5acbf1bd6d6214ace2b7640",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C44.1/s_1_1102.bcl.gz":
        "3306c13c176dffc43e14e5b31e609def1af80c94cc896b226a3734cb497142e9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C45.1/s_1_1101.bcl.gz":
        "e3ec8aba39002e9c3df0e223e2d17561745007e70dae7bbeaa1b3948b97b89ca",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C45.1/s_1_1102.bcl.gz":
        "ea950b194d8c6ed2636af453735cda80f8b4b6c2111a5328ed9d5b2d18722884",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C46.1/s_1_1101.bcl.gz":
        "350e121e089f60868adbabcd243bd60d7f2f20f8e8d006652c372f2fb67d2fdf",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C46.1/s_1_1102.bcl.gz":
        "7da2e2d1468c9829a6e8a64b0afd47e1e7d966f20974fa3ab165659030127f43",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C47.1/s_1_1101.bcl.gz":
        "680707c0f01f209564be83ae9cbfd17e67122cbce9934774a7f7a8e02a4c473c",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C47.1/s_1_1102.bcl.gz":
        "ffa300d03d1a3d2b675474bc0e131f5c030dddea9ffa3a00041491dbbde58ac3",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C48.1/s_1_1101.bcl.gz":
        "b4beca7078e3f7739bebdfffed461951477a7b36014a83f4a63e15c2d1937082",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C48.1/s_1_1102.bcl.gz":
        "ff1b2b39734c64c2a6fd1b21285e19982d953dfbf2eccc774e6a5c69c9d16846",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C49.1/s_1_1101.bcl.gz":
        "b9b4ddd2dc8d88bd6b7e50e4eca355bee1e032336c7eb3c2b0176dec7a696665",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C49.1/s_1_1102.bcl.gz":
        "6d8bef7b65a9b7d3317b9c7c293364d262c7361c292e04520375728cde86ce86",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C5.1/s_1_1101.bcl.gz":
        "5caa11e02302fb27cd2ec82bf8d5fe294fc28959a6f1ab544e8031421978317c",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C5.1/s_1_1102.bcl.gz":
        "8642ca54f196028c58a67d0cbc03787eae86b22c90fb897dcd316d59ffb71236",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C50.1/s_1_1101.bcl.gz":
        "17450e9ecf891c8817192303fdf244ccf3ce464727cad262d0d06b915f00ddc9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C50.1/s_1_1102.bcl.gz":
        "fb10d9860d6e3224596a7242b78bdab5e5a8bd1bf4322d6e2e87644e334350f9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C51.1/s_1_1101.bcl.gz":
        "65bf21f5465dad11e160b36525e1510c2161d875c13e4dbf5a518c4283082d5d",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C51.1/s_1_1102.bcl.gz":
        "db168aab10a7336b8af43ef019821e197443c0289d7489306a0c2a9d23158357",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C52.1/s_1_1101.bcl.gz":
        "202acbba225e57bca3f8e628f7c66b99d778d79b98b30d7afe2e249a78c8d449",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C52.1/s_1_1102.bcl.gz":
        "a4141344c4ddd429241e2844423592b069b065e119c65e849c86b7b3bf1c8ae9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C53.1/s_1_1101.bcl.gz":
        "5fe208b94bd037910f82acd52b16bb63f8afab2a6c26d4c475d201c93c98bed4",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C53.1/s_1_1102.bcl.gz":
        "f18f5e91472a2ba8de047f30d30be71db74d3f6121aca39f6356b14a6aeea9d9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C54.1/s_1_1101.bcl.gz":
        "af2230301e06b671dd1efcd80e045072b23636aa71ba902b35a67bced1d70491",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C54.1/s_1_1102.bcl.gz":
        "8bb29a86c673657dc377e9bd989f76c628db77eae0aacb5214f5abd6abe41a79",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C55.1/s_1_1101.bcl.gz":
        "442d59a39351e9f61df473508351916802e443a0cb69126817ff882e6a422122",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C55.1/s_1_1102.bcl.gz":
        "b7f057c33a1c86826584f388193b4ad5cfbc19824810193e4d67df52f8cd0711",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C56.1/s_1_1101.bcl.gz":
        "544b4782079d0eb82f887b01bb41f97ef4e6016bcb2f0f11e7c3388d35156f1d",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C56.1/s_1_1102.bcl.gz":
        "f4f4952e1938b54d895f32f8613d811fecfccfb1c9ec7e07f28eaa273a8f62fc",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C57.1/s_1_1101.bcl.gz":
        "bbbd3d3fa09882d8f91b893f5b512e0f50d38177456549d94b2bac6bc0f9a703",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C57.1/s_1_1102.bcl.gz":
        "00da6aadee16cd2d46327bedf356e43770cee509130c214f34dd7cf2639e43fb",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C58.1/s_1_1101.bcl.gz":
        "64eb178c964bacd32d566cce92c7618e5049a61203af768ee37846c3546dbf78",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C58.1/s_1_1102.bcl.gz":
        "4c16bcd61a63272828d71db999f8492bd956cd2ead75ce3c75a22f30a1a9bdc6",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C59.1/s_1_1101.bcl.gz":
        "a4f5af8f29b50c9033c4a77507fb9d16691ffe6080db7138871b6e615212733f",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C59.1/s_1_1102.bcl.gz":
        "35c44da1fe82e481bae5d44fa6b946f74c6fcce147842a15fce05cdfdf0e22fb",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C6.1/s_1_1101.bcl.gz":
        "a0ef1e1488f8663d63b6107f2d7fb0beed531a87bd7d8fbd60f25853a30db02c",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C6.1/s_1_1102.bcl.gz":
        "89decb4a664d6437f79e46d14cd341fc064807e75b15c21a7c65c4ece8148542",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C60.1/s_1_1101.bcl.gz":
        "f8c3328473be6247f7ab00419644b7f43c987f6c2b2bb922d451da76ab25d674",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C60.1/s_1_1102.bcl.gz":
        "e0eb3f80f1f9527f089c57d08d850548adb81743be804db8b650d40f21dd37a9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C61.1/s_1_1101.bcl.gz":
        "5749f2bc0e7197751d24cfd9b5e91088c8a0c1a2e98184836a3274bb22e4ea8e",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C61.1/s_1_1102.bcl.gz":
        "e94268d0626c06dcc0919566ffc0a827b7455194969bd06fc624659abef5e204",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C62.1/s_1_1101.bcl.gz":
        "d048a824a900603f181bd836384fe1893eb9c49022812f0819c26953820b6070",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C62.1/s_1_1102.bcl.gz":
        "d950a5a7711774d58e50999450fd6c6dfb307a64bb06d6703c50623781f7f00c",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C63.1/s_1_1101.bcl.gz":
        "6884275bac9e66ab71fc57f14197055a970c4515e52827658e81a4ffbc5c3bb7",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C63.1/s_1_1102.bcl.gz":
        "fca8c06b09562cc3a1837e677ec4096378b281ff66685f89bf9cf5382ada7c58",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C64.1/s_1_1101.bcl.gz":
        "7b166b545eefb506daf1f8a485af8a084b111c9a641a92a98bb189385974ace9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C64.1/s_1_1102.bcl.gz":
        "7386fa11ca141f8daa3d738084a5792f98704682bc75768ab62cefd9d738aad5",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C65.1/s_1_1101.bcl.gz":
        "24cda6dfa3f891b873f7055b0bd6181100d20111b75b4fc3b829c6223324eb87",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C65.1/s_1_1102.bcl.gz":
        "873b341b25dae19af4bbb3dea8a5a6931a835fe541205fcdf005145cc5f137fe",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C66.1/s_1_1101.bcl.gz":
        "35240d61f28fc9a6dd5c9928a4542962719b649b6abf4e6e387e974503ead691",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C66.1/s_1_1102.bcl.gz":
        "da532e2598c15d0771e76409d7eb04fa6960f3fe1da6ad45455c21b31abe97ce",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C7.1/s_1_1101.bcl.gz":
        "c5f959f5d02429b5b04723429b7c5906ba18ff5b48b303168351d0f68aa58ec1",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C7.1/s_1_1102.bcl.gz":
        "7659d649d40bd734dde7048ab2e9a18eaf6a96c9c99fa4c65fb7e42d59a692f3",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C8.1/s_1_1101.bcl.gz":
        "7cab6f9539067048fd009d0820f709c1db2c0810c53cd3f760ebfcf54798643e",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C8.1/s_1_1102.bcl.gz":
        "d6bffd8ee0fc21f97d0ff8cd3a6b90222be615a0edb80215dbd6887570157dbc",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C9.1/s_1_1101.bcl.gz":
        "eb4324503e1e0179095d71035baead770a579a849049cdd34acf7ca23799bff8",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/C9.1/s_1_1102.bcl.gz":
        "7198b23c9d092ea0ae52f9bbe6fd14ecf4e0a9f5f0c3190ba8a6d3023f4e4d59",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/s_1_1101.filter":
        "45d4b6cb5a3925e49e8982bc462b326eed5f6330302dc2cd1e34a8ce0b0bcbf9",
    "25T8B8B25T_hiseqx/Data/Intensities/BaseCalls/L001/s_1_1102.filter":
        "45d4b6cb5a3925e49e8982bc462b326eed5f6330302dc2cd1e34a8ce0b0bcbf9",
    "25T8B8B25T_hiseqx/Data/Intensities/s.locs":
        "0c992de9987888fe0c15e9cd8467df12416b83f576400321795e8e1bfe9fcffa",
    "130321_SL-MAK_0035_FC000000000-A306B/InterOp/TileMetricsOut.bin":
        "1e28381fa246d9d752f6c6fa9f37de28a0c8403abe9a29f167201f82f810a014",
    "130321_SL-MAK_0035_FC000000000-A306B/RunInfo.xml":
        "460b7e7057fbf81f25fea66c18d7ef9bfb803296db28269ccb47d23e48a09ce8",
    "130321_SL-MAK_0035_FC000000000-A306B.illumina_lane_metrics":
        "9647b922e6b77d0f5efd2cfe7f534d3ece36111d5224f08f6d5a2d200b3bdb6a",
    "130401_SL-HAC_0022_BH07PBADXX/InterOp/TileMetricsOut.bin":
        "66bd4f0fd9b1de93e422f0353abed51cf22128af215bafc8e4b99f0f67e3d0a0",
    "130401_SL-HAC_0022_BH07PBADXX/RunInfo.xml":
        "3518efcae8ed7672353673e1dee69ad690a289076d23f302037150fea0061202",
    "130401_SL-HAC_0022_BH07PBADXX.illumina_lane_metrics":
        "d53856678eb0c042a4f3477352946d66c9cf7c368c16fb0e6eca539b8d54e5b5",
    "tileRuns/A67HY/A67HY.illumina_lane_metrics":
        "b6b6d6061f683af13f81ce3594c88cf43545044f52692fe0729c0e5bfa8d7759",
    "tileRuns/A67HY/A67HY.illumina_phasing_metrics":
        "6a3cf5192354f71615ac51034b3e97c20eda99643fcaf5bbe6d41ad59bd12167",
    "tileRuns/A67HY/InterOp/TileMetricsOut.bin":
        "bf71a9864637c85e2a0eab7357fb847621e30b585a1115bf62e9241f45648b43",
    "tileRuns/A67HY/README":
        "a3e48994be8297bae169d2216941cbc4e571a9fee1d904befd5f7a3543f90aa8",
    "tileRuns/A67HY/RunInfo.xml":
        "8ac461f4aba65c57339a3d0f786063abe3248875b30cb40693740193a06b6e25",
    "tileRuns/A7LE0/A7LE0.illumina_lane_metrics":
        "40c387958c15d61ba1c97fdb9c6ab5fae19ebae9899fcd8ced1e138e3993c8b6",
    "tileRuns/A7LE0/A7LE0.illumina_phasing_metrics":
        "54ec2a3fca35d1b9b7fe2bab3dae7ca10bd5007a2cbdf91f5a9239cbe10266ad",
    "tileRuns/A7LE0/InterOp/TileMetricsOut.bin":
        "4a598f08438544c86693497782e48dcf7f9189fd7ed30a880818923041e012de",
    "tileRuns/A7LE0/README":
        "43b720c6231b1118383fa643a30eb2e67fbed8631ad203e02fed949818f83a82",
    "tileRuns/A7LE0/RunInfo.xml":
        "f21c7292dc189356d5e99efebc6da81b1295f4f00d7bc8f2b6a9cfad3942e2fb",
    "tileRuns/H7BATADXX/H7BATADXX.illumina_lane_metrics":
        "ce22c44e735871d57c66367600348a06932e2311383bd64812c590eb44f89410",
    "tileRuns/H7BATADXX/H7BATADXX.illumina_phasing_metrics":
        "5534c3a73d3b86249e82bc86512f2d6bec081fe355e034ea81e13cbbc76af89a",
    "tileRuns/H7BATADXX/InterOp/TileMetricsOut.bin":
        "dafa0ddbdd8e2972596cd0b918c95e7df844208b86c2b1ab6387d912c09c9397",
    "tileRuns/H7BATADXX/README":
        "b286c7d79f9498c15b4c4808f8a9f743af39c80c3c6cd0fea10a688ce93bfe43",
    "tileRuns/H7BATADXX/RunInfo.xml":
        "f9f5186a9b4db53fdbbbe34228488c0417ac74fe1a67d6efe59bfd7956e141b5",
    "tileRuns/H7H7RADXX/H7H7RADXX.illumina_lane_metrics":
        "c1cf005ae94d8f3f1e536a806b15dc78c5676b5a3b68659866292b2ef55a8fef",
    "tileRuns/H7H7RADXX/H7H7RADXX.illumina_phasing_metrics":
        "9fbf2f2cc294331c1f7f9d40f449df7cfb1773aba83302bf87cb8e65ea5b7f13",
    "tileRuns/H7H7RADXX/InterOp/TileMetricsOut.bin":
        "8233ee2d7b08ba9ef85814495e06b3b2c9fbcb6bb7c0917db7a7589b682858a2",
    "tileRuns/H7H7RADXX/README":
        "7d76b4c4a9347ed92eaba4337ed0eda8983d204ce3175cad14b5121828140e4d",
    "tileRuns/H7H7RADXX/RunInfo.xml":
        "1b8e1986faa8797a75febb13d350da32378939ceb34744dbf020ab24aaee5229",
    "missing_phasing/InterOp/TileMetricsOut.bin":
        "a6dc7defd6a6fa913db4c67e572c5e3a7d94e892cfa5c6791aa38ef3a97394b8",
    "missing_phasing/RunInfo.xml":
        "6fb667585860146857587955dd20c999fa951334e79bcf43bd3dc16a2d2b7da2",
    "missing_phasing/missing_phasing.illumina_lane_metrics":
        "d510a40cfdda8ab5ea5b794a9496d69d117052a99c013c0dbe30ec069f102aea",
    "missing_phasing/missing_phasing.illumina_phasing_metrics":
        "84fb837866f5dcfc3f2dbe61cafcf06cb4f3cf1facba2d765699f0a79aef5890",
    "readerTests/bcl_failing.bcl":
        "50769c9ff8bff36ba66c0e77d9bfe01084e46d44d4bdf68a694efa68fefffe5d",
    "readerTests/bcl_failing2.bcl":
        "a2d4bb4ce36004bda3bbb3feecc60f502aa326e3ca5a838c3e9b559cc6994a81",
    "readerTests/bcl_passing.bcl":
        "71d56992b8b39ad582dec09d7eb1989a1a54749272e7d750caf65adf30399c3b",
    "readerTests/bcl_tooLong.bcl":
        "869713ae29cd287d841439019b83b9762f63eb7567f0682f3418e7b449cec8d3",
    "readerTests/bcl_tooShort.bcl":
        "d1084ec7dec2fa6060f7581489b5ba078b893471ac831cbdf64cecb928144ea7",
    "readerTests/cbcls/C1.1/L001_1.cbcl":
        "5a6f1c8923b79c7aa062cf91dd16cd3b91b0a9a746ef3d3f8c4f96d0cd4332cf",
    "readerTests/cbcls/C2.1/L001_1.cbcl":
        "8bc2958f9a10822353e5094943e40be51967d85e71c753fd3bd9243a9e968faf",
    "readerTests/cbcls/C3.1/L001_1.cbcl":
        "33789d4474d7bfae5dcbaa115d060695a7832ffa82b356e246efced68ef7220a",
    "readerTests/cbcls/tile_1101.filter":
        "b107b69ee5dc2bc2ca2c86e9ab5edfc9d5aa1bc6dd3c6ad41c5cd954d18ccc33",
    "readerTests/pf_badOpeningBytes.filter":
        "097775cf5cdfe1f2bbf4dd58ce75fd89647acc3ddec584da7ed81615bfff2039",
    "readerTests/pf_badVersionBytes.filter":
        "2031b514aa6aa5ace5b018b8dbc05445380a04545e2110a8f241c186844009d4",
    "readerTests/pf_failing1.filter":
        "4543de8e9f6dbc45ea60a79c79c063ea59489f11e49ffdbfc015af5e62f243ba",
    "readerTests/pf_failing2.filter":
        "d5d4d38918f063b716160b22b87a186b0de0948ed233764c1aefc0029a722a85",
    "readerTests/pf_passing.filter":
        "afdeb488bd033bbe81e60890d3968762b08d7b454b6cdf015ead8dcea9feb3bd",
    "readerTests/pf_tooLarge.filter":
        "bf7025778f73ff73e1176673e74908a6b4d86d5c400434ab79ec922cf71f9378",
    "readerTests/pf_tooShort.filter":
        "70af8a997fa40a3c3f47d26052482aca24bbc2ce66d2cd2da3b4d6974d6f0e3c",
    "readerTests/s_1_1101_pos.txt":
        "63a5b954c0f9633673d52af5dbce4ca78ec8d96fef8899db77ccfe02df511999",
    "readerTests/s_1_6.locs":
        "249d5570edf556ca3fd719c4ee6920c3538550a4edfc1ca85b830a070255ceb7",
    "readerTests/s_1_7.locs":
        "08cf32e9f43f48d022998ed86061ce50f24e88e871846d83ee78dc8eccbbd551",
    "readerTests/s_2_1101_pos.txt":
        "a59de890853fe74342875a583c92608a1c13f87a1c3699bb3743a1ff1c5b1e2a",
    "readerTests/s_3_2102.clocs":
        "2fb0da8ce8c55784bb5e49eabdc491982b3ae7edc51e08e9aaf1c07cc76e5b15",
    "readerTests/tile_1101.filter":
        "b107b69ee5dc2bc2ca2c86e9ab5edfc9d5aa1bc6dd3c6ad41c5cd954d18ccc33",
}


W36_MANIFEST_FILE = Path(__file__).with_name("illumina_w36_manifest.json")
W36_CBCL = "151T8B8B151T_cbcl"
W36_CIBM = "CollectIlluminaBasecallingMetrics/25T8B25T"
W36_LOCS = f"{W36_CBCL}/Data/Intensities/s.locs"
W36_LOCS_POSITIONS = 50
W36_PARAMS = "barcode_params/25T8B8B25T.library.params"
W36_DUAL = "barcode_params/25T8B8B25T_dual.txt"


def w36_manifest():
    """{relative path: SHA-256}: `files` (the cache files copied) and `derived` (files written here)."""
    return json.loads(W36_MANIFEST_FILE.read_text()) if W36_MANIFEST_FILE.is_file() else {"files": {}, "derived": {}}


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def selected(cache):
    """(source path, relative destination) of every file copied from `cache`, sorted."""
    cache = Path(cache)
    out = []
    for folder, (suffixes, _) in BCL_FOLDERS.items():
        for path in sorted((cache / folder / "Data").rglob("*")):
            if path.is_file() and not path.name.startswith("._") and path.name.endswith(suffixes):
                out.append((path, str(path.relative_to(cache))))
    for folder in LANE_FOLDERS:
        base = cache / LANE_TESTS / folder
        for path in sorted(base.rglob("*")):
            if path.is_file() and not path.name.startswith("._"):
                out.append((path, str(path.relative_to(cache / LANE_TESTS))))
        sibling = cache / LANE_TESTS / f"{folder}.illumina_lane_metrics"
        if sibling.is_file():
            out.append((sibling, str(sibling.relative_to(cache / LANE_TESTS))))
    reader = cache / "readerTests"
    for path in sorted(reader.rglob("*")):
        if not path.is_file() or path.name.startswith("._"):
            continue
        relative = path.relative_to(reader)
        if (relative.parts[0] == "cbcls" or path.name.startswith(("bcl_", "pf_"))
                or relative.as_posix() in READER_FILES):
            out.append((path, f"readerTests/{relative.as_posix()}"))
    return out


def selected_w36(cache):
    """(source path, relative destination) of every cache file the W36 rows copy, sorted."""
    cache = Path(cache)
    out = []
    base = cache / W36_CBCL / "Data" / "Intensities" / "BaseCalls"
    for path in sorted(base.rglob("*")):
        relative = path.relative_to(cache)
        if not path.is_file() or path.name.startswith("._") or "barcodes" in relative.parts:
            continue
        if path.suffix in (".cbcl", ".filter") or path.name == "barcodeData.1" or path.name.endswith("_barcode.txt.gz"):
            out.append((path, str(relative)))
    whole = cache / W36_CIBM
    for path in sorted(whole.rglob("*")):
        if path.is_file() and not path.name.startswith("._"):
            out.append((path, str(path.relative_to(cache))))
    for path in sorted((cache / "125T125T" / "Data" / "Intensities").rglob("*")):
        if path.is_file() and path.suffix in (".filter", ".clocs") and not path.name.startswith("._"):
            out.append((path, str(path.relative_to(cache))))
    out.append((cache / "25T8B8B25T" / "library.params", W36_PARAMS))
    return out


def derived_w36(cache):
    """{relative path: bytes} of the files W36 writes from cache files: `s.locs` cut to its first
    W36_LOCS_POSITIONS positions with the header count rewritten, and the tab file of the 64 dual
    barcodes of library.params with the labels ExtractIlluminaBarcodes reads."""
    cache = Path(cache)
    full = (cache / W36_LOCS).read_bytes()
    cut = full[:8] + struct.pack("<I", W36_LOCS_POSITIONS) + full[12:12 + 8 * W36_LOCS_POSITIONS]
    rows = [line.split("\t") for line in (cache / "25T8B8B25T" / "library.params").read_text().splitlines()[1:] if line]
    text = "barcode_sequence_1\tbarcode_sequence_2\tbarcode_name\tlibrary_name\n"
    text += "".join(f"{b1}\t{b2}\t{name}\t{library}\n" for b1, b2, name, library in rows)
    return {W36_LOCS: cut, W36_DUAL: text.encode()}


def barcode_plan_folder(base):
    """synthetic/barcode_calls: a BCL folder of 8B8B whose B cycles hold planted dual barcodes (exact,
    one and two mismatches, ties, one to three no calls, all N, low qualities, an EAMSS tail, random)
    on two tiles, with clocs positions (CollectIlluminaBasecallingMetrics asks for them)."""
    rs = "4T8B8B4T"
    hook = run_folder.barcode_calls(PLAN_BARCODES, PLAN, 361, rs)
    run_folder.hiseq_folder(base, rs, {1: [1101, 1102]}, 44, positions="clocs", seed=36, calls=hook)
    return hook


# Four dual barcodes (two 8-mers each). Each differs from the next (the last from the first) in an even
# number of places, 2 or 14, so a `tie` read is the same distance from both.
PLAN_BARCODES = ["ACGTACGTTGCATGCA", "ACGTACCTTGCATGAA", "CATGCATGGTACGTAA", "TTAACCGGAATTCCGG"]
PLAN = ["exact", "mm1", "mm2", "tie", "nocall1", "nocall2", "nocall3", "allN", "lowq", "eamss_tail", "random"]


def low_quality_folder(base):
    """synthetic/bcl_low_quality: raw BCL bytes of quality 0 (C, G, T: 1 to 3) and quality 1 (4 to 7)
    in cycle 3 of one tile: ExtractIlluminaBarcodes fails on them (BclQualityEvaluationStrategy)."""
    def calls(rng, count, cycle):
        made = run_folder.random_calls(rng, count)
        if cycle == 3:
            made[2], made[5], made[9] = ("C", 0), ("G", 0), ("T", 1)
        return made
    run_folder.hiseq_folder(base, "4T4B4T", {1: [1101]}, 20, positions=None, seed=37, calls=calls)


def cbcl_barcode_folder(base):
    """synthetic/cbcl_barcodes: a CBCL lane of 8B8B on tiles 1101, 1102 and 2101 (two surfaces) with
    planted barcodes in the B cycles and `Data/Intensities/s.locs`."""
    rs = "4T8B8B4T"
    hook = run_folder.barcode_calls(PLAN_BARCODES, PLAN, 362, rs)
    run_folder.cbcl_folder(base, rs, 1, [1101, 1102, 2101], 2, 22, seed=38, calls=hook)
    return hook


def barcode_txt_folder(base):
    """synthetic/barcode_txt: filter and clocs files and `_barcode.txt` files for
    CollectIlluminaBasecallingMetrics alone: tile 1101 a `.txt` (with a `#` line, a lower-case
    barcode and N rows), 1102 a `.txt.gz`, 1103 both."""
    base = Path(base)
    rng = random.Random(39)
    clusters = 20
    names = {1101: "ACGTACGT", 1102: "TTGGCCAA", 1103: "GATTACAA"}
    bc = base / "Data" / "Intensities" / "BaseCalls"
    for tile, barcode in names.items():
        run_folder.filter_file(bc / "L001" / f"s_1_{tile}.filter", [rng.random() < 0.7 for _ in range(clusters)])
        run_folder.clocs(base / "Data" / "Intensities" / "L001" / f"s_1_{tile}.clocs",
                         run_folder.random_xy(rng, clusters))
        lines = []
        for i in range(clusters):
            if i % 5 == 4:
                lines.append(("NNNNNNNN", "N", "", 8, 0))
            elif i % 5 == 3:
                lines.append((barcode[:-1] + "T", "N", barcode.lower(), 1, 6))
            else:
                lines.append((barcode, "Y" if i % 2 == 0 else "N", barcode, 0, 5))
        if tile in (1101, 1103):
            run_folder.barcode_txt(bc / f"s_1_{tile}_barcode.txt", lines)
        if tile in (1102, 1103):
            run_folder.barcode_txt(bc / f"s_1_{tile}_barcode.txt.gz", lines, gz=True)
    text = (bc / "s_1_1101_barcode.txt").read_bytes()
    (bc / "s_1_1101_barcode.txt").write_bytes(b"# written by hand\n" + text)


def eamss_folder(root):
    return run_folder.hiseq_folder(root, "24T", {1: [1101, 1102]}, 60, positions="clocs", seed=35,
                                   calls=run_folder.eamss_calls)


def synthetic(out):
    """Write the synthetic folders under `out/synthetic`."""
    base = Path(out) / "synthetic"
    pf = {1101: [(i * 7) % 20 < 13 for i in range(20)], 2101: [(i * 7) % 20 < 9 for i in range(20)]}
    run_folder.cbcl_folder(base / "cbcl_ok", "12T2B10T", 1, [1101, 2101], 2, 20, seed=11)
    run_folder.cbcl_folder(base / "cbcl_bad_size", "12T2B10T", 1, [1101, 2101], 2, 20, seed=11, bad_size=True)
    run_folder.cbcl_folder(base / "cbcl_pf_only", "12T2B10T", 1, [1101, 2101], 2, 20, seed=12,
                           pf_excluded=True, pf=pf)
    gap = run_folder.hiseq_folder(base / "bcl_gap", "4T2B4T", {1: [1101, 1201]}, 20, positions="clocs", seed=13)
    (gap / "L001" / "C3.1" / "s_1_1201.bcl").unlink()
    run_folder.placeholder_tile_metrics(base / "bcl_gap" / "InterOp" / "TileMetricsOut.bin",
                                        {1: [1101, 1201, 1301]})
    eamss_folder(base / "bcl_eamss")
    barcode_plan_folder(base / "barcode_calls")
    low_quality_folder(base / "bcl_low_quality")
    cbcl_barcode_folder(base / "cbcl_barcodes")
    barcode_txt_folder(base / "barcode_txt")
    run_folder.lane_v3_folder(base / "lane_v3", [(1, 6, False), (2, 4, True), (3, 6, False)], [1, 2],
                              [1101, 1102], seed=14, cycles_with_tiles=[1, 16],
                              phasing_cycles=[1, 6, 11, 16])


def write_tree(out, cache=CACHE):
    """Write the tree into `out`; return {relative path: SHA-256 of the file written}. Raises when
    a cache file is missing or differs from MANIFEST or the W36 manifest."""
    out = Path(out)
    w36 = w36_manifest()
    for source, relative in selected(cache):
        data = source.read_bytes()
        if MANIFEST.get(relative) != sha256(data):
            raise SystemExit(f"make_illumina_fixtures: {relative} is not the file of the manifest")
        target = out / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    for source, relative in selected_w36(cache):
        data = source.read_bytes()
        if w36["files"].get(relative) != sha256(data):
            raise SystemExit(f"make_illumina_fixtures: {relative} is not the file of the W36 manifest")
        target = out / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    for relative, data in derived_w36(cache).items():
        if w36["derived"].get(relative) != sha256(data):
            raise SystemExit(f"make_illumina_fixtures: the derived {relative} is not the file of the W36 manifest")
        (out / relative).parent.mkdir(parents=True, exist_ok=True)
        (out / relative).write_bytes(data)
    missing = sorted(set(MANIFEST) - {relative for _, relative in selected(cache)})
    missing += sorted(set(w36["files"]) - {relative for _, relative in selected_w36(cache)})
    if missing:
        raise SystemExit(f"make_illumina_fixtures: the cache lacks {missing[0]} (and {len(missing) - 1} more)")
    for folder, (_, lanes) in BCL_FOLDERS.items():
        run_folder.placeholder_tile_metrics(out / folder / "InterOp" / "TileMetricsOut.bin", lanes)
    run_folder.placeholder_tile_metrics(out / W36_CIBM / "InterOp" / "TileMetricsOut.bin", {1: [1101]})
    synthetic(out)
    return {str(p.relative_to(out)): sha256(p.read_bytes()) for p in sorted(out.rglob("*")) if p.is_file()}


def verify(tree=TREE):
    """The differences between `tree` and MANIFEST and the W36 manifest, as lines."""
    problems = []
    w36 = w36_manifest()
    for relative, digest in sorted({**MANIFEST, **w36["files"], **w36["derived"]}.items()):
        path = Path(tree) / relative
        if not path.is_file():
            problems.append(f"missing {relative}")
        elif sha256(path.read_bytes()) != digest:
            problems.append(f"differs {relative}")
    return problems


def print_manifest(cache):
    print("MANIFEST = {")
    for source, relative in selected(cache):
        print(f'    "{relative}":\n        "{sha256(source.read_bytes())}",')
    print("}")


def write_w36_manifest(cache):
    """Rewrite illumina_w36_manifest.json from the cache."""
    files = {relative: sha256(source.read_bytes()) for source, relative in selected_w36(cache)}
    derived = {relative: sha256(data) for relative, data in derived_w36(cache).items()}
    W36_MANIFEST_FILE.write_text(json.dumps({"files": files, "derived": derived}, indent=1, sort_keys=True) + "\n")
    print(f"{len(files)} files, {len(derived)} derived")


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=TREE)
    ap.add_argument("--cache", type=Path, default=CACHE)
    ap.add_argument("--verify", action="store_true", help="check the committed tree against the manifest")
    ap.add_argument("--print-manifest", action="store_true")
    ap.add_argument("--write-w36-manifest", action="store_true", help="rewrite illumina_w36_manifest.json")
    args = ap.parse_args(argv)
    if args.write_w36_manifest:
        write_w36_manifest(args.cache)
        return 0
    if args.print_manifest:
        print_manifest(args.cache)
        return 0
    if args.verify:
        problems = verify(args.out)
        for line in problems:
            print(line, file=sys.stderr)
        return 1 if problems else 0
    if args.out.exists() and args.out == TREE:
        shutil.rmtree(args.out)
    files = write_tree(args.out, args.cache)
    print(f"{len(files)} files, {sum((args.out / p).stat().st_size for p in files)} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
