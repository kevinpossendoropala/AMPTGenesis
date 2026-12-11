# O+O at 200 GeV, b = 2 fm

One AMPT event (string melting, no hadronic cascade: NTMAX = 3, `ioscar 3`) for the tests and
the physics checks. 595 partons, Npart = 23.

Made with the public AMPT at commit fcff210
(<https://github.com/the-nuclear-confectionery/AMPT>), gfortran 13.3:

```bash
git clone https://github.com/the-nuclear-confectionery/AMPT && cd AMPT && git checkout fcff210
make ampt
cp /path/to/this/folder/input.ampt input.ampt && cp input.ampt ana/
./ampt < /path/to/this/folder/seed
# ana/ampt.dat, ana/parton-initial-afterPropagation.dat, ana/parton-collisionsHistory.dat
```

`input.ampt` is AMPT's own with the system, energy, impact parameter and NTMAX changed; the
seed (`seed`, read from standard input) is 20261211. Two runs on Delta gave identical files.
