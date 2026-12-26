Changes since 1.5:

- **Safer blow-up check:** after every time step the app checks all velocity values for NaN and infinity (three values before) and stops if it finds one. The check takes well under 1 % of a time step in our single-thread test on 64 × 64 × 64.
- **Same results:** the numerical method and the results are unchanged.
- **More verification (source code):** the test programs for exact solutions and Tollmien–Schlichting waves now check their results and report failures, and a growing oblique wave was added; see the README.

**Install:** download `OpenChannelDNS-1.6.apk` on your Android phone and open it. It installs as an update over 1.4 or 1.5 and keeps your settings. If you have version 1.3 or older, uninstall that first, because the signature changed in 1.4.

Requires Android 8.0 or newer. Signing certificate SHA-256: `400906141a4a2f8c1f0c106723fd9d910863f2ee361a4f9e8d7cad75f28321f8`

Source: `main` at d247420.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
