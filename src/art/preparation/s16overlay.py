ii=g.get_images(full=True)[0][0]
box=g.get_image_rects(ii)[0]
base=Image.open(io.BytesIO(doc.extract_image(ii)['image'])).convert('RGB')
dr=ImageDraw.Draw(base)
xx=g.rect.width/740; yy=g.rect.height/478
def place(a,y,b,Y,s,k='ER',size=9):
 r=((a*xx-box.x0)/box.width*base.width,(y*yy-box.y0)/box.height*base.height,(b*xx-box.x0)/box.width*base.width,(Y*yy-box.y0)/box.height*base.height)
 dr.rectangle(r,fill='white')
 pt=min(size*xx,(b-a-1)*xx/fm[k].text_length(s,fontsize=1.0))
 st=(a+b)*xx/2-fm[k].text_length(s,fontsize=pt)*.5
 mk(g,(st,(y+Y)*yy*.5+.35*pt),'',s,k,pt,0,1,(.12,.21,.28))
place(29,201,396,226,'Species, pathways and putative methionine (MP3461) at the first joint measurement','EB',10)
place(400,204,519,225,'Slope (95% CI)',size=10)
place(565,203,625,225,'Positive',size=10)
place(661,203,717,225,'Negative',size=10)
for y,n in [(259,81),(341,107)]:
 place(25,y,102,y+17,str(n)+' patients')
 place(638,y,731,y+17,'Putative methionine')
place(45,379,698,395,'PWY-702    L-methionine biosynthesis II              PWY-I9    L-cysteine biosynthesis from L-methionine',size=10.2)
place(36,396,706,411,'Each line denotes a pairwise association. The lower line links the species to MP3461. Pathway position does not imply mediation.',size=9.6)
place(25,412,714,431,'None of 2,293 estimable within-admission combinations met the multiple testing threshold for all three associations.',size=9.6)
doc.xref_set_key(ii,'DecodeParms','null')
doc.update_stream(ii,base.tobytes(),compress=True)
print('embedded image translated',box)
