# Input data for Assignment 2

Two exercises fit model parameters to measurements that were handed out with the assignment. The files belong to the course, so they are not stored in this repository. Place them in this folder before running Ex. 1 or Ex. 4; every other exercise runs without them.

| File | Used in | Content | Read with |
|---|---|---|---|
| `samples.txt` | Ex. 1, identification of shaft stiffness and damper coefficient | Accelerometer samples of the two disks at 100 Hz over 0–10 s: time, acceleration of disk 1, acceleration of disk 2 (columns 2 and 3 are used) | `readtable` |
| `Profile.txt` | Ex. 4, identification of motor constant and resistance | Measured angular velocity of the second disk: time [s], Ω₂ [rad/s], numeric only | `importdata` |

The script finds the files through the local function `data_file`, which looks in this folder and stops with a clear message if a file is missing.
