# To check on macOS and Linux

One line per change: commit, what to look at, how.

- 581bf20c orientation cube: drag it a little and let go over it (stays), tap it on a touch screen, Y arm points along the green axis.
- 078d9850 split a body: point at, pick and move the smaller half; it lights up, not the larger. Hover on edges and corners as before.
- "Exploded view: large assemblies…": slider smooth on a large assembly, bodies return exactly.
- "Home: a double click…": double click on a card opens the whole project.
- kernel-lab 1db5211, b9424ac, 4255844, 93afce6, db30dec and the two after them: plain arithmetic, nothing that depends on the system. `cargo test --release` in `kernel`, and `--test replays` in `bezier-adapter/native/bzk-glue`.
