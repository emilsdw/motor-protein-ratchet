# Model of a random walk in a ratchet potential

This project was originally developed by Erik Pakozdi Sande, Emil Sebastian Dyrseth Wullum, and Sigve Gravem Isaksen as part of the course **TMA4320 – Introduction to Scientific Computation** at NTNU in 2025. We have also revisited and published the other two projects from that semester, Project 2 (The Josephson effect) and Project 3 (Simulation of phase separation in a binary mixture), which can be found on our respective GitHub profiles.

Erik Pakozdi Sande and Emil Sebastian Dyrseth Wullum have since revisited and further developed this project, fixing bugs, improving the code structure, and reorganizing the implementation.

ChatGPT was used as an AI-assisted tool to help convert the original Jupyter Notebook into a GitHub repository, making the project more accessible and easier to navigate. It was also used to help document and present the previous coding work.

The original assignment associated with this project can be found on the TMA4320 course website for the spring 2025 semester: [https://wiki.math.ntnu.no/tma4320/2025v/start](https://wiki.math.ntnu.no/tma4320/2025v/start)

This project models motor-protein motion with a one-dimensional random walk. Each particle can move left, move right or stay at its current site. A periodic sawtooth potential switches on and off. While it is off, particles diffuse. When it switches back on, a particle can settle in a neighboring well.

![Positions of three particles at the end of each switching cycle](figures/particle_trajectories.png)

The [project notebook](notebooks/motor_proteins.ipynb) follows the original exercises.

| Exercise | Calculation |
| --- | --- |
| 1 | Derive the diffusion solution and the three step probabilities. |
| 2 | Simulate walks in constant, linear, tilted cosine and quartic potentials. |
| 3 | Follow individual particles and measure cycle-averaged current as the switching time and asymmetry change. |
| 4 | Compare the numerical current with the analytical estimate and examine the effect of barrier height. |

The static-potential functions, including `p_pluss`, `p_minus` and `partikkel_Bevegelse`, appear in Exercise 2. The functions shared by Exercises 3 and 4 are in [flashing.py](src/motorratchet/flashing.py). The model uses a 200-site periodic ring. $N_x$ is the number of sites per sawtooth period and $T_p$ is the number of steps in each half-cycle. The current is measured in signed lattice steps per particle per time step.

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
jupyter lab notebooks/motor_proteins.ipynb
```

Use **Restart Kernel and Run All Cells** to run the exercises in order. The notebook sets the NumPy random seed in its first code cell.

Run `python scripts/run_simulation.py` to recompute the [figures](figures/), or add `--from-saved` to export the existing notebook plots.

[MIT License](LICENSE)
