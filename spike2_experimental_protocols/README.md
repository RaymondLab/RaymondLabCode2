# Spike2 experimental protocols

Spike2 scripts that run VOR and OKR learning experiments on the lab rigs.
A protocol moves the chair and the drum, switches the light and the lasers, records the
signals, and saves each recording together with the settings that produced it.

- [Part 1: For a lab member](#part-1-for-a-lab-member) - install a rig and run an experiment.
- [Part 2: For a developer](#part-2-for-a-developer) - how the code works and how to add a protocol.

This page describes the sine protocols in full. The integrator and step protocols are in
the same folder and use the same `utils` files, but they are not described here yet.

---

## Part 1: For a lab member

### What a rig needs

| Item | Detail |
|---|---|
| Spike2 | Version 10.27 or later. A protocol stops at the start, with a message, on an older version. |
| Hardware | A CED Power1401 that drives the drum and the chair and reads the eye, drum, and chair signals |
| This code | At exactly `C:\Users\Public\RaymondLabCode2`. The path is fixed in the code. |
| Git for Windows | Lets each recording store the version of the code. Without it the recording says `code=unknown`. |
| `machine_settings.txt` | The values of this rig (see the next section) |

### Install a rig (one time)

1. Clone this repository to `C:\Users\Public\RaymondLabCode2`.
2. Make the machine settings file:
   - Copy `machine_settings.template.txt` to `machine_settings.txt` in the same folder.
   - Fill in **each** value for this rig. A protocol stops at the start, with a message, if a value is missing or not valid. The Log window names the line.
   - Git ignores `machine_settings.txt`, because each rig has its own. Each protocol start copies the file to `C:\Users\Public\RaymondLabCode2_machine_settings_backup.txt`, if it has no error.
3. Add a button for each protocol to the Spike2 Script bar:
   - In Spike2: **Script** menu > **Script Bar List** > **Add**.
   - Select the protocol scripts in `spike2_experimental_protocols\sine_protocols` (each `.s2s` file except `sine_core.s2s`).

#### The machine settings file

Each line is `name=value`. A line that starts with `#` is a comment.

| Group | Names | Meaning |
|---|---|---|
| Rig | `rigID` | The name of the rig. Each recording stores it. |
| 1401 | `voltageMax` | The output range of the 1401, in volts. It must match the hardware. |
| Drum and chair commands | `drumVelocity2Voltage`, `drumVelocityOffsetInitial`, `chairVelocity2Voltage`, `chairVelocityOffsetInitial`, and the four `...Position...` values | How a velocity or a position becomes a command voltage, and the offset that holds the motor still |
| Channel scale and offset | `<channel>_chScaling`, `<channel>_chOffset` | How the voltage of a channel becomes its units on the screen and in the file |
| Ports | `<channel>_port` | Where each signal is connected (see below) |

A port value has one of four forms:

| Form | Meaning |
|---|---|
| A number, for example `3` | The port of the 1401 that the signal is connected to |
| `talker:NAME` | The signal comes from a Spike2 talker with this name |
| `from:NAME` | Spike2 calculates the channel from another channel |
| `none` | This rig does not have the signal |

The eye position channels (`hepos1`, `hepos2`) and the TTL channels must be numbers. The drum
and chair feedback channels (`htpos`, `hhpos`, `htvel`, `hhvel`) cannot be `none`.

### Run an experiment

1. **Start the protocol.** Click its button on the Script bar. A toolbar appears. The Log
   window shows the values of the rig and the block plan.
2. **New File.** This opens the sampling window with all channels.
3. **Start sampling** with the Start button of the Spike2 sampling control panel.
4. **Check the settings.** Open **Expmt Settings** (and **Opto Settings** in an opto protocol)
   if you need values that are not the defaults. After you close the dialog, read the block
   plan in the Log, for example:

   ```
   Block plan:  3 PRE, 3 TRAIN, 2 MID, 3 POST  (11 blocks, a GAP before each)
   Types:       train = VORx2 (600 s), test = VORD (45 s), gap = 5 s  |  total about 36.9 min
   Order:       PRE PRE PRE TRAIN MID TRAIN MID TRAIN POST POST POST
   ```

5. **Run Expmt.** The button changes to **Stop Expmt**. The Log shows one line at the start
   and the end of each block.
6. **Wait** for `EXPERIMENT COMPLETE!` in the Log. You can type notes with **File Comments**
   at any time. The experiment continues while that dialog is open.
7. **Quit.** This stops sampling and saves the recording:
   - Type the name of the mouse (letters and digits only). If the recording continued for more
     than 5 s after the end of the run, the same dialog has a check box. With its tick, the saved
     files end 5 s after the END marker. Remove the tick to keep the complete recording.
   - Select the folder in which the new session folder is made.
   - Confirm the name.

One start of a script gives one run. For a new run, press **Quit** and start the script again.

### What you get

Quit makes one session folder for the recording:

```
sub-<mouse>_date-<YYYYMMDD>T<HHMMSS>_exp-<type>\
    sub-..._exp-<type>.smrx       the recording, with all channels
    sub-..._exp-<type>.smr        the same recording in the older file format, for the MATLAB tools
    sub-..._exp-<type>.s2rx       the look of the recording when Spike2 opens it
    sub-..._exp-<type>_log.txt    the text of the Log window
```

The date and time is the moment when sampling started.

### The protocols

| Script | What it runs | `<type>` in the name |
|---|---|---|
| `sine_standard` | Test blocks before (PRE) and after (POST) a set of training blocks, with optional test blocks between the training blocks (MID). Training types: VORx2 (gain up), VORx1, VORx0 (gain down), VORD, OKR, Pretest-Only, NoStim-Dark, NoStim-Light. | `vorx2`, `vorx1`, `vorx0`, `vord`, `okr`, `pretest`, `nostimdark`, `nostimlight` |
| `sine_test_battery` | Test blocks of several conditions, in an order that you set | `battery` |
| `sine_calibration` | One block for the calibration of the eye position signals with the camera | `calibration` |
| `sine_opto_bilateral-general` | VORD training with optogenetic stimulation at set times of every Nth cycle | `optovord` |
| `sine_opto_st-bilateral-singles`, `sine_opto_st-bilateral-doubles`, `sine_opto_st-unilateral-singles` | Single-trial optogenetic stimulation during VORD training: one delay (or one pair of delays) for each stimulus | `optovord` |

### If something goes wrong

| What you see | What to do |
|---|---|
| A message at the start about the rig settings file | Correct `machine_settings.txt`. The Log names each line that is wrong. |
| A line in the Log that starts with `[ERROR]` | The line says what failed. Tell the developer, and send the `_log.txt` file. |
| `[ERROR] Sampling stopped during the run` | Sampling was stopped before the run ended. Press **Quit** to save what was recorded. |
| You need to stop a run | Press **Stop Expmt** or **Quit**. The two stop the motors. |
| You cancelled the save | The recording stays open in Spike2 and is **not saved**. Save it by hand with the **File** menu. |
| `code = unknown` in the Log | Git is not installed, or Spike2 cannot find it. The experiment runs, but the recording does not store the code version. |

When sampling ends, Spike2 sets the drum and chair commands to 0 V and all digital outputs to
low. So the motors, the light, and the lasers do not stay on if sampling is stopped by hand.

---

## Part 2: For a developer

### Folder layout

```
RaymondLabCode2\
    machine_settings.template.txt    the names of the rig values (tracked)
    machine_settings.txt             the values of one rig (not tracked)
    spike2_experimental_protocols\
        sine_protocols\
            sine_core.s2s            the engine that all sine protocols share
            sine_<name>.s2s          one script for each protocol (dialogs, block list, hooks)
            sine_<name>.pls          the output sequencer file of that protocol (timing)
        utils\
            system_functions.s2s             the repository path, temporary files, the code version from git
            read_rig_params.s2s              reads and checks machine_settings.txt
            sampling_window_config.s2s       the channels, the look of the window, the file comments
            unit_conversion_functions.s2s    units to sequencer values
            save_recording.s2s               the session folder, the export, the Log file
        integrator_protocols\, step_protocols\    not described here yet
        images\                              pictures for the opto dialogs
```

### How the parts work together

- **One `.s2s` and `.pls` pair for each protocol.** A member selects a protocol by its Script
  bar button. The protocol script includes `sine_core.s2s`, and the core includes the `utils`
  files.
- **The sequencer does the timing.** The `.pls` file runs in the 1401 at 1 ms for each step.
  It makes the sine commands, counts the cycles of a block, and ends each block at the end of
  a cycle. A script error does not leave a motor in the middle of a movement.
- **The script does the order.** `ToolbarIdle%()` in the core runs many times each second. It
  reads the sequencer variable `V1` (`BlockFlg`). When no block runs, it writes the end marker
  of the last block, then sends the key of the next block and writes its text marker.
- **The drift correction** (`driftFix%()`) runs one time for each stimulus period. It compares
  the mean drum and chair position with the expected mean and corrects the two velocity
  offsets with a PI controller. It waits for one period after each block transition.
- **One run for each script start.** `runFlag%` is 0 before the run, 1 during the run, and 2
  after it. `EndRun()` ends a run and writes the reason to the Log.
- **The Log is the record of a run.** Each failure writes a line that starts with `[ERROR]` or
  `[WARNING]`. Quit saves the Log next to the recording.

### What a protocol must supply

The core does not work without these. The comment block at the top of `sine_core.s2s` holds
the same list.

| The protocol supplies | When the core uses it |
|---|---|
| `const sequencerFile$` (before the include) | The path of its `.pls` file, from the `spike2_experimental_protocols` folder |
| `const expName$` (before the include) | The `exp=` value of the `SETTINGS` markers |
| `Proc ToolbarStartup()` | Called by the protocol itself at its start. It must set button 0 to `ToolbarIdle%`, 1 to `ToolbarQuit%`, 2 to `ToolbarNewFile%`, 3 to `ToolbarFileComments%`, and 40 to `ToolbarRunExpmt%`, and disable button 40. |
| `Proc WindowUpdate()` | After "New File" made the standard window. For protocol changes to the window. |
| `Proc SetSequencerValues()` | At "New File", at "Run Expmt", and at each drift correction. It sends all script values to the sequencer variables. |
| `Proc IdleHook()` | At each idle call during a run. Empty if the protocol has no work there. |
| `Func SettingsBlocks$()` | At "Run Expmt". The protocol part of the `blocks` marker. |
| `Func SettingsOpto$()` | At "Run Expmt". The text of the `opto` marker, or an empty text. |
| `Func ExpType$()` | At Quit. The experiment type for the name of the recording. |
| `blockList$[]`, `blockLabelList$[]`, `nBlocks%` | The blocks of the run. `GenerateStandardBlockList()` fills them for a PRE, TRAIN, MID, POST design. |

An entry of `blockList$[]` is two letters, for example `Pp`. The script sends the first
letter to the sequencer at the start of the block, and writes the second letter as a keyboard
marker at its end. The entry of `blockLabelList$[]` with the same index gives the text marker
(see "What a recording holds").

### Sequencer variables and keys

`V1` to `V21`, `V100`, and `V101` have the same meaning in each sine `.pls` file. `V22` and
higher belong to the protocol.

| Variable | Name in the `.pls` file | Meaning |
|---|---|---|
| `V1` | `BlockFlg` | 1 while a block runs, 0 when it ended. The script reads it to step through the blocks. |
| `V2` to `V5` | `DrumOff`, `DrumAmp`, `DrumFrq`, `DrumPhs` | Drum offset, amplitude, frequency, phase |
| `V6`, `V9` | `DrumAng`, `DrumCtr` | Drum angle, and the cycle counter of the sequencer |
| `V7`, `V8` | `NdrumP`, `NdrumT` | Number of drum cycles in a test block and in a train block |
| `V10` to `V13` | `ChairOff`, `ChairAmp`, `ChairFrq`, `ChairPhs` | Chair offset, amplitude, frequency, phase |
| `V14`, `V17` | `ChairAng`, `ChairCtr` | Chair angle, and the cycle counter of the sequencer |
| `V15`, `V16` | `NchairP`, `NchairT` | Number of chair cycles in a test block and in a train block |
| `V18` to `V21` | `Gap1Dur`, `FlashDur`, `Gap3Dur`, `GapCtr` | The three parts of a gap block in sequencer steps, and its counter (not in `sine_calibration.pls`) |
| `V22` and higher | | Protocol values, for example the block types or the opto delays |
| `V100`, `V101` | `DrumTmp`, `ChairTmp` | The drum and chair amplitude that runs at this moment. The drift correction reads them. |

Keys that each sine `.pls` file has:

| Key | Block | Meaning |
|---|---|---|
| `R` | `RESET` | Stop each stimulus and go to the idle loop. The core sends it at "New File", at a stop, at the end of a run, and at Quit. |
| `I` | `IDLELOOP` | The idle loop: hold the drum and chair offsets |
| `L`, `l` | `TTL1ON`, `TTL1OFF` | Light on and off |
| `D`, `C`, `S` (and `d`, `c`, `s`) | | Drum sine, chair sine, and the two together, for use by hand |
| `G`, `P`, `T` | `GAP`, `TEST`, the train block | The blocks of a run (the test battery and the calibration use other keys) |

The sequencer file must have the line `SET 1.000,1,0` (1 ms for each step). `sampleRate` in
`utils/sampling_window_config.s2s` must agree with it.

### What a recording holds

**Channels.** The analysis tools find a channel by its **title**, not by its number.

| Title | Signal |
|---|---|
| `HTVEL`, `HHVEL` | Velocity command to the drum and to the chair |
| `HTPOS`, `HHPOS` | Position command to the drum and to the chair |
| `hepos1`, `hepos2` | Eye position signals |
| `htpos`, `hhpos` | Drum and chair position (feedback) |
| `htvel`, `hhvel` | Drum and chair velocity (feedback) |
| `TTL1` to `TTL5` | Light, camera strobe, left laser, right laser, and one spare |
| `htposTalk`, `hhposTalk` | The talker signals, on a rig that reads the positions from a talker |
| The text marker channel and the keyboard marker channel | See below |

On a rig with `talker:` or `from:` ports, some channels are virtual channels. A normal save
does not store a virtual channel. So `SaveRecording()` exports the recording, and the saved
`.smrx` and `.smr` files hold each channel as a stored channel.

**Keyboard markers.**

| Marker | Meaning |
|---|---|
| `A`, `a` | The start and the end of the run |
| An upper-case letter | The start of a block (the first letter of its `blockList$[]` entry) |
| A lower-case letter | The end of that block |
| `R` | A reset of the sequencer |

**Text markers.**

| Text | Meaning |
|---|---|
| `START`, `END` | The start and the end of the run |
| `SETTINGS ...` | The settings of the run, directly after `START` (see below) |
| `GAP` | The start of a gap block |
| `PRE#1`, `TRAIN#1`, `MID#1`, `POST#1`, ... | The start of a block, with its count |
| A condition name, for example `VORD`, or `CAL` | The start of a block of the test battery or of the calibration |
| `(125ms)`, `(NoStim)`, `(125ms,250ms)` | Single-trial opto protocols: the delay of the stimulus that starts |

**The `SETTINGS` markers.** "Run Expmt" writes two or three text markers with the complete
settings of the run. Each marker has the form `SETTINGS v=1;part=<part>;name=value;...`, and
no marker is longer than 200 characters.

```
SETTINGS v=1;part=blocks;exp=sine-standard;rig=<rigID>;code=<git version>;train=VORx2;test=VORD;nTrain=3;trainDur=600;nTest=3;testDur=45;mid=1;gap=5;flash=0.2
SETTINGS v=1;part=stim;drumAmp=10;drumFreq=1;drumPhs=-90;chairAmp=-10;chairFreq=1;chairPhs=-90
SETTINGS v=1;part=opto;...        (opto protocols only)
```

- `part=blocks`: the core writes `exp`, `rig`, and `code`. `SettingsBlocks$()` of the protocol
  gives the other values.
- `part=stim`: the core writes it.
- `part=opto`: `SettingsOpto$()` of the protocol gives it.
- `code` is the text of `git describe --tags --always --dirty` at the start of the script.
- `v=1` is the version of this form. A new name does not change it. A name that gets a new
  meaning needs a new number.

### Add a protocol

1. Copy the `.s2s` and `.pls` pair of the protocol that is nearest to the new one. Give the
   two files the same new name.
2. In the `.s2s` file, set `sequencerFile$` and `expName$`. They come before the line
   `#include "sine_core.s2s"`.
3. Supply each item of "What a protocol must supply". Keep the dialogs in the protocol script.
4. Make the block list. Call `GenerateStandardBlockList()` for a PRE, TRAIN, MID, POST design,
   or fill `blockList$[]`, `blockLabelList$[]`, and `nBlocks%` in your own procedure.
5. In the `.pls` file:
   - Keep `V1` to `V21`, `V100`, `V101`, and the blocks `IDLELOOP` and `RESET` as they are.
   - Use `V22` and higher for the values of the protocol.
   - Start each block with `MOVI BlockFlg,1` and end it with `MOVI BlockFlg,0`.
   - Set `DrumTmp` and `ChairTmp` to the amplitudes that the block runs.
6. Make `SettingsBlocks$()`, `SettingsOpto$()`, and `ExpType$()` give values that the
   analysis tools know. A condition is a word, not a number.
7. Test on a rig with no animal first. Then add the Script bar button on each rig.

Two rules of the script language shape the code:

- A global variable is visible only below its declaration. So a function in the core cannot
  use a global that a protocol declares.
- A function is visible from each point of the script. So the core can call a function that
  the protocol defines below the include.

### The integrator and step protocols

`integrator_protocols` and `step_protocols` have their own core files. They use the same
`utils` files, so they need `machine_settings.txt` too. They do not have the `SETTINGS`
markers or the save at Quit, and this page does not describe them yet.
