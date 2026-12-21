# Lägenheten

En fotorealistisk lägenhet i three.js som man kan gå runt i, i webbläsaren eller i VR (Meta Quest).

- `index.html` – hela scenen: geometri, procedurella tapeter och material, ljussättning, styrning och WebXR.
- `data/` – möbelmodeller (glTF) och himlar (HDR), sparade som base64-text.
- `tex/` – trägolvets texturer.
- `data/lm_*.webp` – inbakat ljus (ljuskartor) för morgon, dag, kväll, natt och lamporna. Används automatiskt i VR och via knappen *Bakat ljus*. Se `tools/bake/` för hur de räknas fram.

**Styrning i VR:** vänster spak går (vänster avtryckare springer), höger spak vrider, X byter rum, A byter tid på dygnet, B tänder och släcker lamporna.

Möbelmodeller: Khronos glTF Sample Assets (bl.a. Wayfair), CC BY 4.0. Himlar: Poly Haven, CC0.
