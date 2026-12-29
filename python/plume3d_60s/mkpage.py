# index.html from the page of ../plume3d, for ten moments up to 61 s
s=open('../plume3d/index.html').read()
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a); s=s.replace(a,b)
r('Chicxulub plume in 3D','Chicxulub plume to 60 seconds')
i=s.index('<meta name="claude:search"'); j=s.index('>',i)+1
s=s[:i]+'<meta name="claude:search" content="An interactive 3D view of the ASTIM asteroid impact model: the shape of the dust and hot-air plume over Yucatán 66 million years ago, at ten moments between 6 and 61 seconds. Turn the planet, play the sequence, switch surfaces for dust, heat, rising and sinking air on and off, and cut the plume open.">'+s[j:]
i=s.index('<h1>'); j=s.index('</h1>'); s=s[:i]+'<h1>The dust cloud keeps growing up to 61 seconds, while the air at its centre sinks'+s[j:]
r('on={dust:1,core:0,hot:1,up:1,down:1};let ti=4','on={dust:1,core:0,hot:1,up:0,down:0};let ti=9')
r('n<5','n<10'); r('%5','%10'); r('},1300)','},1000)')
i=s.index("const say=["); j=s.index('];',i)+2
s=s[:i]+"const say=['Dust and hot air shoot upward, 33 m/s on average over the impact.','The plume still climbs, but more slowly.','The low air over the impact has turned and begins to sink.','The centre sinks at 21 m/s, its fastest, while the dust keeps spreading.','The dust reaches 15.9° out. The centre still sinks at 21 m/s.','The dust cloud grows on; the hot air inside it no longer rises.','The sinking at the centre slows to 16 m/s.','The hot core is getting lower. Rising air passes 20 km.','The centre sinks more slowly, at 12 m/s.','The dust reaches 19.8° out. Rising air has climbed to 23.5 km, at about 2 m/s.'];"+s[j:]
r('t.dreach/15.9*100','t.dreach/19.8*100')
r('about <strong>5.5 km along the ground</strong>, not 1,700 km on Earth','about <strong>6.9 km along the ground</strong>, not 2,200 km on Earth'); r('The dust reaching 15.9°','The dust reaching 19.8°')
r('The coastlines only show where the model places the impact.</p></div>','The coastlines only show where the model places the impact.</p>\n  <h2>Much of the width comes from smoothing</h2>\n  <p>The model evens out its fields every 10 steps to stay stable, and that also spreads the dust. A second run that smoothed five times less often shows how much: about <strong>half of the widening up to 30 seconds and nearly all of it after that</strong>, measured in a slice along 83° W. At 61 seconds that run’s dust was 26° wide instead of 35°, but it still overhung the ground.</p></div>')
i=s.index('<p>Source: ASTIM run'); j=s.index('</p>',i)
s=s[:i]+'<p><strong>The top of the model</strong> lies at 30 km. An earlier version of this page ended at 20 km: that cut off the rising air after about 45 seconds and roughly doubled its speed near the top. Dust and heat were the same.</p>\n  <p>Source: ASTIM run of 29 December 2026 (<code>output_plume60h30-66</code>), steps 100 to 1000. A model result, not checked against observations.'+s[j:]
# top at 30 km
r('move faster than 3 m/s','move faster than 1.5 m/s'); r('Small patches away from the plume','Patches away from the plume')
r('nj=61,ni=41','nj=D.nj,ni=D.ni'); r('h<=20;h+=5','h<=30;h+=5'); r('multiplyScalar(1.17)','multiplyScalar(1.3)'); r('dist=2.6','dist=3.6')
r('Its ground lies 20 km from the centre and the air above it is 20 km deep','Its ground lies 20 km from the centre and the air above it is 30 km deep')
open('index.html','w').write(s)
