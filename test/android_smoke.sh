#!/usr/bin/env bash
# Install the release APK on an emulator (signed with a throwaway key), press Run and check that the C++ solver
# advances. Used by .github/workflows/android-release.yml. Usage: test/android_smoke.sh app-release-unsigned.apk
set -euo pipefail
APK=$1; ID=io.github.geertbrethouwer.openchanneldns
SDK=$ANDROID_HOME; BIN=$SDK/cmdline-tools/latest/bin; ADB=$SDK/platform-tools/adb
mkdir -p smoke
sudo chmod 666 /dev/kvm
IMG="system-images;android-35;google_apis;x86_64"
yes | "$BIN/sdkmanager" --licenses > /dev/null || true
"$BIN/sdkmanager" "$IMG" emulator platform-tools > /dev/null
export ANDROID_AVD_HOME=$HOME/.android/avd; mkdir -p "$ANDROID_AVD_HOME"
echo no | "$BIN/avdmanager" create avd -n smoke -k "$IMG" -d pixel_6 --force > /dev/null
"$SDK/emulator/emulator" -avd smoke -no-window -no-audio -no-boot-anim -no-snapshot -gpu swiftshader_indirect -memory 3072 > smoke/emulator.log 2>&1 &
timeout 300 "$ADB" wait-for-device
timeout 400 bash -c "until [ \"\$($ADB shell getprop sys.boot_completed | tr -d '\r')\" = 1 ]; do sleep 3; done"

BT=$(ls -d "$SDK"/build-tools/* | sort -V | tail -1)
keytool -genkeypair -keystore /tmp/t.ks -storepass throwaway -alias t -keyalg RSA -validity 30 -dname CN=test 2> /dev/null
"$BT/apksigner" sign --ks /tmp/t.ks --ks-pass pass:throwaway --out /tmp/test.apk "$APK"
"$ADB" install /tmp/test.apk
"$ADB" logcat -c
"$ADB" shell am start -W -n "$ID/.MainActivity"
pid=$("$ADB" shell pidof "$ID" | tr -d '\r' || true)
[ -n "$pid" ] || { echo "FAIL: the app did not start"; "$ADB" logcat -d | grep -A15 -E 'FATAL EXCEPTION|Fatal signal' || true; exit 1; }

# Text of the page as seen by accessibility services, one node per line
dump() { "$ADB" shell uiautomator dump /sdcard/ui.xml > /dev/null 2>&1 && "$ADB" shell cat /sdcard/ui.xml | tr '>' '>\n' | sed 's/></>\n</g' > smoke/ui.xml; }
finish() { "$ADB" exec-out screencap -p > smoke/screen.png || true; "$ADB" logcat -d > smoke/logcat.txt || true; }
trap finish EXIT
run=""
for _ in $(seq 30); do
  sleep 4
  dump || continue
  run=$(grep -oE 'text="Run"[^>]*bounds="\[[0-9]+,[0-9]+\]\[[0-9]+,[0-9]+\]"' smoke/ui.xml | grep -oE '[0-9]+,[0-9]+' | tr '\n' ',' | head -c 60 || true)
  [ -n "$run" ] && break
done
[ -n "$run" ] || { echo "FAIL: no Run button"; exit 1; }
cp smoke/ui.xml smoke/ui_before.xml
IFS=, read -r x1 y1 x2 y2 _ <<< "$run"
"$ADB" shell input tap $(((x1 + x2) / 2)) $(((y1 + y2) / 2))
sleep 25
finish
# The running page redraws all the time, so uiautomator may not find it idle; pause it first (same button).
"$ADB" shell input tap $(((x1 + x2) / 2)) $(((y1 + y2) / 2))
sleep 4
for _ in 1 2 3 4 5; do dump && break; sleep 3; done
"$ADB" exec-out screencap -p > smoke/paused.png
grep -oE '(text|content-desc)="[^"]+"' smoke/ui.xml > smoke/text.txt; head -20 smoke/text.txt
# Only the app's own process counts: uiautomator, the tool behind dump(), sometimes crashes itself.
# A crashing process logs its own exception or signal; an app that was restarted has another pid.
"$ADB" logcat -d --pid="$pid" > smoke/logcat_app.txt
grep -A15 -E 'FATAL EXCEPTION|Fatal signal|UnsatisfiedLink' smoke/logcat_app.txt && { echo "FAIL: crash"; exit 1; }
now=$("$ADB" shell pidof "$ID" | tr -d '\r' || true)
[ "$now" = "$pid" ] || { echo "FAIL: the app stopped or was restarted (pid $pid, now ${now:-none})"; exit 1; }
# The page cannot fall back to JavaScript in the app, but check that Android really loaded the C++ library.
"$ADB" logcat -d > smoke/logcat.txt
grep -m1 -E 'libocdns\.so.*: ok' smoke/logcat.txt || { grep libocdns smoke/logcat.txt; echo "FAIL: libocdns.so was not loaded"; exit 1; }
# the simulated time follows the node "t "
t=$(grep -A1 -m1 '^text="t "$' smoke/text.txt | tail -1 | grep -oE '[0-9.]+' || echo 0)
awk -v t="$t" 'BEGIN { exit !(t > 0) }' || { echo "FAIL: the simulation did not advance (t = $t)"; exit 1; }
echo "simulated time t = $t"
echo PASS
