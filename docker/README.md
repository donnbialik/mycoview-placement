# Container

`Dockerfile` pins every program at the version used for the Clitocybula pilot
(`environment.yml` for the conda programs, the Ubuntu 24.04 package for mPTP, and the
exact ASAP source commit). Build from the repository root:

```
docker build -f docker/Dockerfile -t mycoview-placement .
docker run --rm mycoview-placement                     # prints versions
```

Status (2026-12-06): written from the environment the pilot ran in; the image itself has
not been built yet, because the build machine had no Docker. The first build should be
checked by re-running the benchmark inside it and comparing `calibration.json`.
