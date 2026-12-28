from study import *
import ROOT as R
s=P('/sphenix/tg/tg01/hf/yezhenyu/embedding/TrkEmbedding_shared')
for q in ('tables/tpc_shift_table_79516_2026p007.txt','tables/shift_table_79516_2026p007.txt','maps/fwd79529_static_2026p007.root','masks/tpcdead_79529.txt'):
 shutil.copy(s/q,root/'common')
for p in root.glob('s[0-9]*'):
 t=R.TFile.Open(raw(int(p.name[1:])))
 n=t.Get('T').GetEntries()
 (p/'entries.txt').write_text(str(n))
 print(p.name,n)
 t.Close()