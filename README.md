# Mininec3_object_test

From main.cpp call to:
  FrequencyInput()
  EnvironmentInput()
  GeometryInput()
  PrintCurrent

From GeometryInput call to:
  Connections()
  GeometryOutput()
  ExcitationInput()

From Connections call to:
  WriteConnection()

From PrintCurrent call to:
  ImpedanceMatrix()

From ImpedanceMatrix call to:
  buildZ()
  Factorization()
  MatSolve()
  SourceData()

From buildZ call to:
  Beta_247_315()

From Beta_247_315 call to:
  Gosub102()
  Sub_273_312()

From Gosub102 call to:
  Gosub113()
  Gosub135()

From Sub_272_312 call to:
  Gosub87()

From Gosub87 call to:
  Gosub113()
  Gosub135()

From Gosub135 call to:
  KernelEval()

From KernelEval call to:
  EllipticIntegral()


Programstruktur

- main()
  - PrintCurrent
    - ImpedanceMatrix
      - buildZ
        - Beta_247_315
          - Gosub102  - Vector Potential
            - Gosub113
            - Gosub135
              - KernelEval
                - EllipticIntegral
          - Sub_273_312
            - Gosub87  - Scalar Potential
              - Gosub113
              - Gosub135
                - KernelEval
                  - EllipticIntegral

End                    


