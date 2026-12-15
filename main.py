# Crack 128: fastest Python factorer for integers below 2^62.
# Pipeline: primorial-gcd small factors, deterministic Miller-Rabin,
# square/cube checks, a short resumable Brent rho screen, a batched
# Pollard p-1 stage over the surviving hard composites (one C-coded
# pow() modulo their product), then Brent rho to completion.
import os
import sys
from math import gcd, isqrt

# Odd primes up to 97 and their product, for one-gcd small-factor tests.
SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases.  (2, 7, 61) is exact below 2^32;
# (2, 3, 5, 7, 11) is exact below 2152302898747; the seven-base set
# below is exact below 2^64, so no pseudoprime in range can slip past.
BASES_32 = (2, 7, 61)
BASES_MID = (2, 3, 5, 7, 11)
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Pollard p-1 exponent chunks, hex encoded.  Chunk 1 is lcm(1..2000);
# chunk 2 multiplies the exponent up to lcm(1..8000); chunk 3 up to
# lcm(1..30000).  Raising 2 to the cumulative exponent modulo a prime
# p gives 1 whenever p - 1 is smooth enough, exposing p via one gcd.
P1_HEX = (
    "29cc98f1d1fbce21a00e13ac869ef78b6a4b32f0b371ea76dde82725a850ddd0bbdb685b0958fd0a73c26f1c9831d4f6076216deab73d583ce51fe81211dbede765b6a3d624680e19cb123b58584f190ea85b0e4ea8cc33c11192ff3e2ef726ca135307e6e6fb3b3b44ec3eaea990eb4ba036149aabb72915304d4755161dd21b03198bc05d0b916de7a8c687328f07842fcaaab61af9a1d966b7d0b815d50ca3d560ced8259bb0dfde9c908d005b9dd4e5d9275052296d8c14c753cabbf52769242c2de26043e2c544e72862409c10a26c5f8bf19d93347099741b6bd43677ae51c73f18f509c613d574d168628e8a6ae2e49c797086aec2576833eee8655cd61bad27a55245fa436c63095cab87bf4afabc56c422563953f28f2cfa0e432da15780355bfc5a098ae55bb7d5becb4256005afe4fb4a96293d8e91342a17b34ffa12532ca6356ffde7dd57f6cba0a64d2f8f9752e2c4a5d24cab886f36a1318648054f2cb3ce5400",
    "3916eb67ad9fea339489410623391ec3b1772cd63577a4ff9c84ba9bdff6c8e0a6aa2d9f1e762d42c777a9422f6c4b51b96e9b964a10ae2b8acb93da517dcab2f05d41d21d0edadcf1774dc57334be2a80e498b3a86c92949d2b20b0ab619f7a863310d112ec05656fd0ec9818f75bd9159066012ec9110f5c7a0d8e3d3f22add5af2713eaa921a9278b1f1a12ea745b60929d7d3926a4cf86e5e3c4a0647e3c896d7640013f4cc043cf5652e5e2c8a0a7d81b63a53ca9aa8606336660539522517ccf0a99b372c6282d0f15d7f7fe6450aee3727dd512b5b3005455e0a1bd97d10ca8d6248407ab55f95909b07a126f8684b6b5067c525b76328675a8d16dd9c8cda2c4311c5d01606814589e9481b972d3600655f585eacb348bc928f629d40c8ff152ce64ba7abddf33096d5f35826b56a40a900251ada82382ec0752fc318b4db466f27342be74fff6827b5a608e4f278cb1a1bb9ec571f45ca0758e5073f30ac98c1577c13772bea8672005850b6006ed1a869095ddc4152621e59aa2f8566323823d4951c40520a130ca4982f8501fc4c7d58cab130dc31166f0cb1369cd58926f9e8348f664c017f012b7e334abe905769b03be2037515e0a650d00b28da4477d4e913372e68714fdd875922fb3f7828d3d8b6a0a30b1d3ee902c7f693f5e8b221486f758da419318b4daa3e0a2916fb3b33f209978e7a374ab080b88e00136f5f31af3090a52a3b5f99942ccffb6fadfd72f206a1474a8338fa3385d01d9f52c2c2d11758edff9c904e8674bba90c552c65bc0e21cd3757aaa7e4a151f6010535e6bea9c9df38f2e39762ef2045075426a16d46152226368081e7bc8a4932b8b40105a8e0f0feec53137b98cba38a9d2d3daad931ef4175c9f4f362d343143a7cfc7421e08f0b052f23d074e1e68957a9cc83f6c70f97233c4d95ab91330b2c60127629590ed29e7e9c4074eed83c1d9e9b76b174cfcf6439db077017988d34881816e70279e69ff7c4995b850298380736103db39b214420c989a4d85ef4623576f06f8b1012513611d496c3112dd7dde930d3e710a25b0dc1efee5044099da23040966609e16d14d55d2152ee0429bef62129a642e95cb81f4e1f979b78b2cbc57735014562b9bb7afe2685d009fc07cacbb1819d4d0caea3596ce53a1f7d2c51d220763bf7e6d85634eab75873c8fea500f50f48495f0e7a62f1369849bf6a7e1e2a317aa29a014e9f92286ba79ed6505ea0fdd7535076a164c291e7850113facf571d5091c75fc6dd1dfb60f6e67e5087447c1a7051cdc7a362b7c539ba85e963351b0033277701d1d1e164cbc5298fedddd3a8681cdda74f3b9d3b1ea37f0c8599fc7968c646944f0cb3024c20be89b281c4543cb3ecad1594ccb528b41686918ebf6d538eba1e0c80a45ebcd78726e1c7530a9deb4ebeaf683cd094e3030e1ed41c0d67e028d82a79be11e94a90fe8e5e3f43d73e6e9ece621ff8e9ff6fac7ec85cf5d1bbda10042a17cc1ec868bb6902034",
    "3a98aae8c821ed061fe9796fbf3d70abdff47c1a783e1fa56e573223b41d09e9d1c3b48e3e128d32c3d8323d61f7c44e4a8d46276875a0e44f8bdb886b46158d9ba515b0e1261432fad2d8402c6c8907537f283e06a8ba469b089f4602c5587ebc281ee69fa758fef6e5def22cc12819c94e9810d7f770b9b14449396d9c66c8ca387c9bf7057a7f99a18274fcae84889b7886a1bc3fffce615db542ddd75b70eeb16398662b4558d36743afc817e5523a5fe8b18c6315e1e2013d7711002f5a1526ea5cf2f3ba6031dec6c9ae8db7594e4a9370d499c347b9e006774584074d86bcf65972907aad27180f67271e04db0ee8dd8632373eff851c70fbff1cda5ce2f579b5f34ae5e6303e01eccd8258b6c57435aba70b34d97118c029c3e000ee1c3502f9f62927708949dd4338f103ae4541fa9b0625317d26bb26123f435a84b58728a64d8ac4798bd02ee027efaba9337d529ef9173506b0c6817674c73a5466eb1f56fcf5ffd137530e4259452c24ad7749ce8b7d4f03caad57a51898f4a918eab60326c7d94013175f2a8a7347e29fba2fb2eb5a95bc5e644c3895d2289df8f5047607a86b530af8f0be7e1c80b9d6238a1ce01aee8a98d28133bb50e84bb6d14150973aed0589d4c42a9a0ec79824ae2f5d02b5e2693ca67f83d5a44b3ae0b53d6cb247554fed941423c76afe715ed37a07bbc6fbbb213890f9f8b9a67f65570add6572c5e3a52b3a0b9de3bac096d3335f127d2b4978db5c093cfa4eddf16d0ad6a24be0dcb71101927a4db35f60625938b0352d28b4366959215d17f0fbd3df806a905186d02f754297f42204ce47ec747014586acb72ba1450c297fefed12fb962c34297eedb9415a4918367d855565ebae715d24615c261efbec3458cb4a75970c1116ac9b9c6ea36a0ce3122bb2c7d57e93ec93fa31228db06d23bc52f4727af18537e9e376decb319a151972b95e55cd823dd30534e0b9ffa98fa11295eea8b2a61ef151103af140e9f2cdb972000cf353c9cf2ef7c45d9cc1651faf1207b9636e9fd91c1354e449b6f8a7eddfa867b00a596f9c7abca866dca9847a13c0d87e1f0b8b8925afec54b9a3bbe98d6420d385de08aa9112c762e8ad258a7aa06feeeab2aaa3ed22afde8d324e8f7dd179f8a7aa86dd7d8a1f53793ccd99b89a5d1e0d4b814ebcd00d90a8989bb6a36e21168b0df501fefdce940ae7b02d5334cee7a1fab0fc64503e2945883ce0f710a6946f85518f2abd94f314011511a2b64d0535b0c62e6255dfba64edfb707df9ef793890619699f0488c170421fc3adf24df8d3fc77f1a5dd723ad4354817b09ca3a596f3f5a55815f0db62d9ebf44981d7bc788082ec45b6d02a11a36def184f58a2759e860c30e0c94b0736655a29241a63f3d940901e9b548c7fa12cfcee0d0b25be6051915fc698af423119c3db11690753070b1a4e307a3adeb3c8a05db16aa6f7b91634993c0cb75fab61760b609e6d771aadddbe97c37fc0a148f79cbc1615004df5009f0644601b7c85dc65f69ca341bba1c8c2bd032ff1baeb2cfd75def985a746eee4bc49c8652a5bc8de33db6b6a4b4462ea151fc8f927ba9b1112d36dbf7ce4ca3c6f6a98c33c4d09c7d0cb9dc4baf1f4a3ac4e34d3f4089881d388850cb53aa26111489c6436058c4f4553199932abd8868ae9ebeb27dfab45ad18e769a61b8047c01bd92d5697abc392fa56838c71d2e953516be1959afb9ba7488ea26f982eae08eb651d9fb310d26e1e9704ff13ff6fff87eea7da39d26088bfe81b33eeddf8445ea838e1067a96aad787d541bfbbd0730f6702eadbe86d9cb6796664bc48540d4f0062c2525219dc12efe74b7d80ef6151a728a82557d9f6c762ae39ef59cd62a2a9579a4a60bba173e3d7aad38bdf80e3df7935058cbda4e51259b85d29488ab895242a30f565e5256925b869b1e913edc5d1a1cffb0b54d9307a20b533b259af15ffe659980f3448ad099855dd938b5ceab6bc2babc5f90d5ef2626ae4e2e4d098ddbc94e983fb6a1573977c4dd41b94739a89f220b8ae77a3589d9ccbe40339fe0c699cce1c348b9d329d76e1a6832a686ecd1c98766b3ad48e0de192fc74b48ad18f89205ef9980bb0f09a55f8ef19e09e8abe13d5f3d9ca98a0199e74611eb5fc804b0b7bf6bdcab5519d16733d976ee2a07168874b34b7624c8390cf200483611df4f43dab3cac7b6684eadf32cf9ac5c3b73b4f0de95735bd146087aa6f272435893ccf70f8260122069054cdde4bc0ee09d74bec4ee5dd2263083e6990e1356c257b1a59aee352a44849fb0b6f6246fa9c5e812105392e697dd7c70ca0c74b1bd49f45d1f2b22251ff1eeebfdde7853074fd99fce7f61e70c411c677c06b5fa6bc8eadf1a5c1ad67f8bfd02d8d47643ad06befd91e68d83c856b0862124e1ff6643c799b2afe1116a91cf281bffaa4a62286e8a321b529e858a41e37ad2177deb8ee246b8acaae33514d6b5e2e803e4dd3ccbb856ca19c728a0a7091dec372e2661c95c4e9a6b8204adbe0a22897e28a05a3d4b32d7884adf3d6ce1b06cd55c581e53d04a28d3bfb8c961e3766f4462f6e42bbdbc4c04a915ddafb35ff9a1c7ef915ff1b6286f3bbb031cd2c8a4cbb22b0cbb38ffbfe2f504695604ed07330c21086722df93f074355da936402d277fba02b9dd85647a3f0fb8df09ce726d94bbea3748d1a92a94ad26b54f3765028e57fe6a8e9297c06e71ae2ae5b0f647afff25958914ac4649b76fa6208117f79909800e9526f70caaa3fdf39184474738a155a6c7400ead9410ada2fd78c42a7b26a71bd605253e07f45f2ce5a8dac78c5f2c431f49ab00606d38998bbed9fde29050a5cb325023f15572fd692c747c2284d6491df7890dd5dd62dcbeeeda6d3fbf6901548337be96f29a99a2e17d89b2d8ed2b5c238c5ef29decd35ca6f29e8999ec86afee01c040e94cc1dc19e3127f52045b8fe1efd29da28b8bd3acf3314826f38d14da8ca0fde472e864ce464a8652a8a0a6610b3feb2cd67569b801029d2a5b1d50dc228b19d304b739d58f4bb51bbc575153f5eb4ba43322e8b83ca1af08dc71cbeb4b3c5a1a50ae2f6590467cbc417467fb214de35fe44a56f81c8302016377306112bcea6da32c4317c226ba8a66dccd442594f707656ad4f651f4272b79f51c8ce31906cdda754daca208c0b6954f38180ad544caf88ad3c34950188ac689809c7618a051d85313973e9520126386001850503cf3cb92968fbc003f50e4f9969c809b6a5541e17dec0a3f51ec1aaf87b83efd526dd98a45992fa9d0862c4eb5e30e8ef646b0255358482d1641908e0f539da7d9aa209052d0a3358e44d1eabecce78d8f3677b5c316fb898c98eebda03cd549b61a318078873d5991854548e31ed41c714303967a1b725e7f87bc149931d87f26e504466132d834fca01cdcbd22788c55d637cfce153c3e1c2b313963f7d281b1d1d08dd77cc89c4c37ed9e779ed9ee88d057c0ff3b6c05bfd9473871d85fdea0da20555e8864d49ef4f3c0ee1f6f8a486d1fb1ca2733748c8291bfde3d4a5773a944d0bb6b4811978a308f9d657dc2013f57e2da94a9bd7f4eb59c46d35a3bf0ab346e6044e3b198c64191e8e179bf33ef58b996b5152a01b5d392bf118cb3567882df0cdd2ec9d1b33f37a84354091c163ab5109454cb1a6d4a6b3e53c52c1f3e1638a363212241e6854d09822743432013978c1c214e7ef8c1b630497639812d6cf31fab172a8774130cd8eaffca79e8a04f3b44797da97a1e58b6bc8a0a7524c50990f636ac8c5c432b2a481d2831d73bcdb205c3dcaf5edb583047fdfb2c327e311e55aa7ce1d8530e5f5a9d2ccfb42cb62994061c7452cc6502e5111924f78365c9ca267a29b1be91bede3998e47dfef8da4d31b31455218cf14c239962982e2f9485aabc2b361a426bb3ebb96971160dcbcaf6014106db31c4a0db7daefc5d5ffe1dd9de713639b0b3439291ac04748ae2bb8679c9d5edb70486b84be6a0b48102d60423c8cead46ac1e0a504213b46d7abf517f9578fa8eba9ffe1d101af540b8e81dbc1349330874a4017a5fc96c64232eabac6b46241c76625aa3c578f26b1ed3d1b6c6aeb4b04d107bd441525a3512cee85603861fcde8e15062114fb69e0576d2861e409919a23b8895ead552b04b5df410e8976a7037dae30a939d9eb260398c5dece93f3cb8d23cdd0ec7bd2ab5b892d892e411496c1be05b2a767e189421b4ce967930943b1daf97d3c351017d59b11a2406f70877d93c947624fea0030ac5c7a1a87ae8ea6e4260c01551bd59e75fd79cddd226c1e0700b6510eb4a5caf1aff8b50cfb33e553c30bad29a46949b2724d6fef830caf43e69c74dd75fad2ed30ed820833e4f6c29e42ab36784f41e3691aac6e77114d88b95362fa1d736a53acded100ba8c631aee2bd14f7115ee9ac3444b04da971dd179aee39ca0a4543829e5435ddf245fac4b3839f881d8fb109042e6f2ae159ce25c8f8a4c1896be48828b51385b1f76b93d1cb0d8703021510c7c70f7e7e49fa3bc5a6e0674b4bbda02b8ca47dd04c63bb13369a798220ab3ef201866c80f6cf06ab090586105ea14eca4dbfe72bad367a68339a4522bff90b2f9a3d7d44299ddf0f78bce6a2e6a883beb4799e9eda0172e5e25baf9c6dfc830930c6f6b25c49b949f2b750a3824750387f279d6adca35f79bbe8f764d7c9201c75f17a5f0d8745bb0bfe617b2788027c7c63ff7df566e4d2418b08159e4578169346259864aa987c3e421e702fcac208d63c354bb10f39d8821bb38dc8029b303d61b87300c0a3ae7df061ebfdd520878c43191f035783164defef6605d95d579f8ee7e2bce38d474f2aad6a7665093d66bd932f0c31a1fb2615273044c0ee169cb236e1a9436ced5462022c80f35e9c22040c271387bce0c8d8beb859c279e93814c2d4f3041a6982af119ae7b810e5a8f11f978c1e81dd5ef065828e1d278c7d361af4efa9626d67ab93914bc630a36bf332b845bf89142cd52fd162c15f27bbff5029b3d39794d00666fe2b5afeda424c31015bddff60ee57dea8341bbc0e546b0afe4aa9f8c90b976d726f1b5e9c24664d80e8eaa667f968e703514045e54b39902c80247205e54e1fcb9bb8e8635411754a43124c6e4e4983e071b7593c38b3cccc9b12ed8a0e55bb2f590d5feea8836f3432f9578c6c844a22841c070962e0a23b73da4a9ce4a26e895edaecc948ac37b21b4e93574dd731e18df4058c891958651bb5014646dc5d0371db41b5bab43ce15f94d1431db07c3b5d88798a2aab255f3be600a818f0de823215190d083b69b69de6432416cb88c4e6f948eae5a59f280daf971031f6e039ea3e872e7ccf715c1f01e90ddf6d5392a20b6c54cdebca4d54df6c79725451cd4a98ede406c96405fe6b2fdfcf495ac2f96f7475eba65bbb3801988a317444e8fe5208f23be0bf9e01440c20d5fb21cb8bad82a790ad5073be34fd981c73bae30082fa8da9ac096086a220fbefb563be8457f8932ebebb37692958d9c07f4366836090a4c671814583a304b96c50389fc",
)

_prime_cache = {}
_factor_cache = {}


def is_prime(n):
    """Exact primality for n < 2^64 (deterministic Miller-Rabin)."""
    cached = _prime_cache.get(n)
    if cached is not None:
        return cached
    if n < 4294967296:
        bases = BASES_32
    elif n < 2152302898747:
        bases = BASES_MID
    else:
        bases = BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    result = True
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            result = False
            break
    _prime_cache[n] = result
    return result


def rho_run(n, state, budget_batches):
    """Brent-style Pollard rho with batch gcd, resumable across calls.

    The checkpoint y stays fixed for a phase of r steps (r doubling);
    q accumulates the product of (x - y) modulo n and one gcd per
    batch of up to 64 steps tests the whole batch.  Returns
    (factor, state); factor is None when the batch budget ran out,
    in which case the returned state resumes exactly where it stopped.
    A failed polynomial (gcd collapses to n even after backtracking,
    or an absurdly long phase) restarts deterministically with c + 1.
    """
    if state is None:
        x = y = 2
        r = 1
        q = 1
        done = 0
        c = 1
    else:
        x, y, r, q, done, c = state
    batches = 0
    while True:
        if done == r:
            y = x
            r <<= 1
            q = 1
            done = 0
            if r > 1048576:
                c += 1
                x = y = 2
                r = 1
                q = 1
                done = 0
                continue
        batch = r - done
        if batch > 64:
            batch = 64
        xs = x
        for _ in range(batch):
            x = (x * x + c) % n
            q = q * (x - y) % n
        done += batch
        g = gcd(q, n)
        if g > 1:
            if g < n:
                return g, None
            # The batch product collapsed modulo n: replay it step by
            # step to isolate the first colliding difference.
            x = xs
            for _ in range(batch):
                x = (x * x + c) % n
                g = gcd(x - y, n)
                if g > 1:
                    break
            if 1 < g < n:
                return g, None
            c += 1
            x = y = 2
            r = 1
            q = 1
            done = 0
            continue
        batches += 1
        if budget_batches is not None and batches >= budget_batches:
            return None, (x, y, r, q, done, c)


def p1_batch(items):
    """Batched Pollard p-1 over hard items; returns {id(item): factor}.

    One pow() modulo the product of the active moduli advances every
    number at once in C.  After each exponent chunk, a gcd per number
    extracts any factor whose p - 1 was smooth enough.  Numbers whose
    gcd collapses to n itself are left for rho.
    """
    found = {}
    active = list(items)
    modulus = 1
    for item in active:
        modulus *= item[0]
    a = 2
    for chunk_index, hex_text in enumerate(P1_HEX):
        if not active:
            break
        if chunk_index == 2:
            # The long final chunk only pays while the shared modulus
            # stays small, and not for a lone mid-size composite whose
            # rho run would probably be short anyway.
            if len(active) > 7:
                break
            if len(active) == 1 and active[0][0] < 72057594037927936:
                break
        a = pow(a, int(hex_text, 16), modulus)
        still = []
        for item in active:
            n = item[0]
            g = gcd(a % n - 1, n)
            if g == 1:
                still.append(item)
            elif g < n:
                found[id(item)] = g
            # g == n: both factors smooth at once; rho will split it.
        if still and len(still) < len(active):
            modulus = 1
            for item in still:
                modulus *= item[0]
            a %= modulus
        active = still
    return found


def solve(xs):
    """Return a list of sorted prime-factor lists, one per input."""
    # Deduplicate identical inputs; factor each distinct value once.
    uniq_index = {}
    uniq = []
    for value in xs:
        if value not in uniq_index:
            uniq_index[value] = len(uniq)
            uniq.append(value)
    results = [[] for _ in uniq]
    # Stack items are (value, multiplicity, result index).  Hard items
    # are [value, multiplicity, result index, rho state or None] for
    # large composites that survive the cheap stages.
    stack = [(value, 1, i) for i, value in enumerate(uniq)]
    while stack:
        hard = []
        while stack:
            n, mult, idx = stack.pop()
            if n == 1:
                continue
            if n & 1 == 0:
                v = (n & -n).bit_length() - 1
                results[idx].extend([2] * (v * mult))
                n >>= v
                if n == 1:
                    continue
            g = gcd(n, PRIMORIAL)
            if g > 1:
                for p in SMALL:
                    if g % p == 0:
                        cnt = 0
                        while n % p == 0:
                            n //= p
                            cnt += 1
                        results[idx].extend([p] * (cnt * mult))
                        if n == 1:
                            break
                if n == 1:
                    continue
            if is_prime(n):
                results[idx].extend([n] * mult)
                continue
            root = isqrt(n)
            if root * root == n:
                stack.append((root, mult * 2, idx))
                continue
            approx = round(n ** 0.3333333333333333)
            cube_root = 0
            for cand in (approx - 1, approx, approx + 1):
                if cand > 1 and cand * cand * cand == n:
                    cube_root = cand
                    break
            if cube_root:
                stack.append((cube_root, mult * 3, idx))
                continue
            known = _factor_cache.get(n)
            if known is not None:
                stack.append((known, mult, idx))
                stack.append((n // known, mult, idx))
                continue
            if n < 281474976710656:  # below 2^48 rho alone is quick
                factor, _ = rho_run(n, None, None)
                _factor_cache[n] = factor
                stack.append((factor, mult, idx))
                stack.append((n // factor, mult, idx))
            else:
                hard.append([n, mult, idx, None])
        if not hard:
            break
        # Screen each hard composite with a short rho budget: this
        # peels off medium factors cheaply and identifies the truly
        # hard survivors.  Screening steps are not wasted -- the rho
        # state resumes afterwards if p-1 does not split the number.
        survivors = []
        for item in hard:
            factor, state = rho_run(item[0], None, 40)
            if factor is None:
                item[3] = state
                survivors.append(item)
            else:
                _factor_cache[item[0]] = factor
                stack.append((factor, item[1], item[2]))
                stack.append((item[0] // factor, item[1], item[2]))
        if survivors:
            # Batched p-1 over the largest survivors (at most eight,
            # so the shared modulus stays near 500 bits); the rest go
            # straight back to rho.
            survivors.sort(key=lambda item: item[0], reverse=True)
            batch = survivors[:8]
            rest = survivors[8:]
            found = p1_batch(batch)
            for item in batch:
                factor = found.get(id(item))
                if factor is None:
                    rest.append(item)
                else:
                    _factor_cache[item[0]] = factor
                    stack.append((factor, item[1], item[2]))
                    stack.append((item[0] // factor, item[1], item[2]))
            for item in rest:
                factor, _ = rho_run(item[0], item[3], None)
                _factor_cache[item[0]] = factor
                stack.append((factor, item[1], item[2]))
                stack.append((item[0] // factor, item[1], item[2]))
    for factors in results:
        factors.sort()
    return [results[uniq_index[value]] for value in xs]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    data = None
    out_path = None
    if in_dir:
        names = [name for name in os.listdir(in_dir)
                 if name.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join(in_dir, name), "rb") as handle:
                data = handle.read()
            out_path = os.path.join(out_dir or in_dir,
                                    name[:-3] + ".out")
    elif os.path.isdir("/input"):
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join("/input", name), "rb") as handle:
                data = handle.read()
            out_path = os.path.join(out_dir or "/output",
                                    name[:-3] + ".out")
    if data is None:
        data = sys.stdin.buffer.read()
    numbers = list(map(int, data.split()))
    if not numbers:
        return
    count = numbers[0]
    xs = numbers[1:1 + count]
    lines = [" ".join(map(str, factors)) for factors in solve(xs)]
    text = "\n".join(lines) + "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        parent = os.path.dirname(out_path)
        if parent and not os.path.isdir(parent):
            os.makedirs(parent, exist_ok=True)
        with open(out_path, "w") as handle:
            handle.write(text)
        try:
            os.chmod(out_path, 0o644)
        except OSError:
            pass


if __name__ == "__main__":
    main()
