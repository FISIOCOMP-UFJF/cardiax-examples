# Wedge transmural: efeito eletrotônico no APD

Parede de 10 mm (x = 0 é o endocárdio) com o modelo TT2 e estímulo no endocárdio.
As tags de `celltypes` são 0 = epi, 1 = M e 2 = endo.

| Caso | Tipos celulares | APD em −70 mV (ms) |
|---|---|---|
| `wedge_m` | 100% M | 378 a 382 |
| `wedge_hetero` | endo/M/epi = 20/60/20 | 295 a 369 |
| `wedge_uncoupled` | os mesmos, sem acoplamento | 282 (endo), 378 (M), 287 (epi) |

O acoplamento suaviza a transição de APD entre as regiões.

![APD em função de x](apd_esperado.png)

## Como rodar

Com o `monodomain` no PATH e `h5py` e `matplotlib` instalados:

```bash
./run.sh
```

O gráfico é salvo em `apd_wedge.png`.
