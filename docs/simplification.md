# Alternative routes and simplification

The hall with three obstacles: find one route per homotopy class with the penalty method, shorten each route within its class, and map the bottlenecks.


```python
import numpy as np
import cfsrouting as cfs
from matplotlib import pyplot as plt

m = np.zeros((100, 130), np.uint8)
m[30:50, 30:50] = 1
m[55:60, 55:60] = 1
m[70:90, 90:110] = 1
start, end = (5, 5), (95, 125)
grid = cfs.Grid.from_mask(m)
```

## Step 1: one route per homotopy class

`penalty_alternatives` repeats shortest path + penalty and keeps a route only if it is not homotopic to a route kept before. It stops after `patience` rounds without a new class.


```python
res = cfs.penalty_alternatives(grid, m, start, end, factor=2.0, max_iter=2000, patience=300)
print(f'{len(res.alternatives)} classes in {res.iterations} rounds')
for a in res.alternatives:
    print(f'cost {a.cost:7.1f}  stretch {a.stretch:4.2f}  found in round {a.iteration}')
```

    7 classes in 765 rounds
    cost   163.7  stretch 1.00  found in round 1
    cost   172.4  stretch 1.05  found in round 10
    cost   196.0  stretch 1.20  found in round 64
    cost   215.8  stretch 1.32  found in round 99
    cost   226.6  stretch 1.38  found in round 100
    cost   241.5  stretch 1.47  found in round 208
    cost   397.6  stretch 2.43  found in round 465



```python
n = len(res.alternatives)
fig, axes = plt.subplots(2, (n + 1) // 2, figsize=(4 * ((n + 1) // 2), 7))
for ax, a in zip(axes.flat, res.alternatives):
    ax.imshow(m, cmap='gray_r')
    ax.plot(a.path[:, 1], a.path[:, 0], color='red')
    ax.set_title(f'stretch {a.stretch:.2f}')
    ax.axis('off')
for ax in list(axes.flat)[n:]:
    ax.axis('off')
```


    
![png](simplification_files/simplification_4_0.png)
    


## Step 2: shortest route within each class

`string_pull` replaces sub-paths by straight segments as long as the segment touches no obstacle and the region in between is empty, so the class is kept. `douglas_peucker(..., mask=m)` is the homotopy-constrained variant of Douglas-Peucker.


```python
fig, axes = plt.subplots(2, (n + 1) // 2, figsize=(4 * ((n + 1) // 2), 7))
for ax, a in zip(axes.flat, res.alternatives):
    pulled = cfs.string_pull(m, a.path)
    ax.imshow(m, cmap='gray_r')
    ax.plot(a.path[:, 1], a.path[:, 0], color='red', alpha=0.4)
    ax.plot(pulled[:, 1], pulled[:, 0], 'o-', color='blue', ms=3)
    ax.set_title(f'{cfs.path_length(a.path):.0f} -> {cfs.path_length(pulled):.0f}')
    ax.axis('off')
for ax in list(axes.flat)[n:]:
    ax.axis('off')
```


    
![png](simplification_files/simplification_6_0.png)
    


## Step 3: bottleneck map

The mean edge weight after many penalty rounds is high where many routes must pass. Start and end cells are always on every route, so they dominate the raw values; the colour scale is clipped at the 99th percentile to show the corridors.


```python
usage = cfs.bottleneck_map(grid, start, end, iterations=300, factor=1.5)
show = np.log(np.where(usage > 0, usage, np.nan))
plt.figure(figsize=(6, 5))
plt.imshow(show, cmap='magma', vmax=np.nanpercentile(show, 99))
plt.colorbar(label='log mean edge weight (clipped)')
plt.title('bottleneck map')
```




    Text(0.5, 1.0, 'bottleneck map')




    
![png](simplification_files/simplification_8_1.png)
    

