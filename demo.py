from input_data import *
import random
rng=random.Random(3102)
with open('synthetic.csv','x',newline='') as stream:
    out=csv.DictWriter(stream,fieldnames=fields)
    out.writeheader()
    for g in (1,2,3):
        for j in range(39):
            row={k:rng.uniform(1,20) for k in fields}
            row.update(GROUP=g,SEX=rng.choice([1,2]),AGE=rng.randint(40,65),ICV=rng.uniform(1200,1700),BRAIN=1100+rng.random()*60,TOTALGM=650+rng.random()*100)
            row['FOG DEGREE']=rng.randint(1,36) if g==1 else ''
            out.writerow(row)
