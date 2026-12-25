# mutual-capacitance, baseline tracking

**Electronic Circuits and Network Analysis - EGC 211**

*[@aniruddh-balaji](https://github.com/aniruddh-balaji), [@roomroofroot](https://github.com/roomroofroot)*

- baseline tracking on a mutual-capacitance sensor model (3x3 electrode grid)
- non-ideality of slow temperature drift (leading to drift in capacitance factor) modeled and corrected using filters

---

## 1. Mutual-Capacitance Sensor

![sensor](img/sensor.png)
*Figure 1.1: Charge amplifier, peak envelope detector, and hold stage.*

---

## 2. Analog RC Baseline Estimator

![baseline](img/baseline.png)
*Figure 2.1: First-order RC low-pass baseline filter and unity-gain difference amplifier.*

---

## 3. Main Circuit

![main](img/main.png)
*Figure 3.1: Time-division multiplexed (TDM) sensor column paired with the baseline readout block.*

---

## 4. LTSpice Plots

![ltspice-sim-1](img/1.png)
![ltspice-sim-2](img/2.png)

---

## 5. Output: Post Filtering

baseline tracking using low-pass vs. st processing with kalman filter

| Finger Placement Prediction (1D Centroid) | Circuit-Only vs. Kalman Filter (channel 2) |
| :---: | :---: |
| ![finger-1](img/f1-pos.png) | ![out-1](img/f1.png) |
| ![finger-2](img/f2-pos.png) | ![out-2](img/f2.png) |
