# Inbakat ljus

Ljuskartorna i `data/lm_*.webp` (förlustfri WebP med lätt dithering) är förberäknade med strålföljning:
direkt sol och lampor med mjuka skuggor, himmelsljus genom fönstren
och tre studsar av indirekt ljus. De lagrar irradians, log-kodad:
`E = 2^(v*17-10) - 2^-10`.

Steg (från repots rot, med sidan serverad lokalt):

1. `node tools/bake/export.mjs` – exporterar geometri, material och lampor från sidan till `bake/in/`.
2. `g++ -O2 -std=c++17 -o unwrap unwrap.cpp && ./unwrap 4096 4096` – egna lightmap-UV:er i en 4096-atlas.
3. `python3 prep.py` – material och himmel (HDR) för bakningen.
4. `g++ -O3 -march=native -ffast-math -fopenmp -o baker baker.cpp`
5. `SKYBOOST=2 python3 run.py <dag|morgon|kvall|natt|lamps> 4096 8 8 192 3 4` – ca 4–5 min per set på två kärnor.
6. `python3 encode.py out/E_<set>.f32 4096 data/lm_<set>.webp`, `python3 meta.py` (rummens ljusnivå för ögonanpassningen) och `python3 uvout.py 4096 data/lm_uv.bin.txt`.

Om scenens geometri ändras måste alla steg köras om, eftersom UV-ordningen följer geometrin.

Kontroll av flimmer: `python3 coplanar.py` listar ytor som ligger i samma plan och överlappar (z-fighting). Kvarvarande träffar ska bara vara baksidor mot väggar eller undersidor.
