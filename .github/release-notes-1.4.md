Changes since 1.3:

- **More accurate time stepping:** the solver is now second order in time (it was first order). The old pressure gradient is part of each prediction step and the projection only corrects it, as in [CaNS](https://github.com/CaNS-World/CaNS). In a test with an exact solution the time error at Δt = 0.04 is 50 times smaller. A time step takes about 10 % longer.
- **More verification:** the solver is tested against Tollmien–Schlichting waves from linear stability theory and against exact solutions with pressure; see the README.
- **First signed release build.** Earlier versions were debug builds.

**Install:** uninstall any earlier version first, because the signature has changed (this clears your saved setup). Then download `OpenChannelDNS-1.4.apk` on your Android phone and open it. Later versions will install as updates.

Requires Android 8.0 or newer. Signing certificate SHA-256: `400906141a4a2f8c1f0c106723fd9d910863f2ee361a4f9e8d7cad75f28321f8`

Built from `main` at 92ae837.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
