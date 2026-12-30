import numpy as np
D='/private/tmp/claude-501/s/228721547976/scratchpad/d1428/an/'
b=np.load(D+'b64_fm_253.npy.npy') if False else np.load(D+'b64_fm_253.npy')
s=''.join(map(str,b)); k=s.find('0010110111010100')+16
rest=b[k:]; nb=len(rest)//8
by=bytes(int(''.join(map(str,rest[i*8:i*8+8])),2) for i in range(nb))
print('after sync',len(rest),'bits ->',by.hex(' '), 'leftover bits',''.join(map(str,rest[nb*8:])))
def crc16(data,poly,init,refin=False,refout=False,xorout=0):
    c=init
    for x in data:
        if refin: x=int(f'{x:08b}'[::-1],2)
        c^=x<<8
        for _ in range(8): c=((c<<1)^poly)&0xFFFF if c&0x8000 else (c<<1)&0xFFFF
    if refout: c=int(f'{c:016b}'[::-1],2)
    return c^xorout
# try every split: frame = data[:n] + crc(2)
for n in range(1,nb-1):
    body=by[:n]; got=by[n:n+2]
    for name,poly,init,ri,ro,xo in [('IBM/ARC',0x8005,0,True,True,0),('IBM init FFFF (Si443x)',0x8005,0xFFFF,False,False,0),('IBM nonref 0',0x8005,0,False,False,0),('CCITT FFFF',0x1021,0xFFFF,False,False,0),('CCITT 0',0x1021,0,False,False,0),('MODBUS',0x8005,0xFFFF,True,True,0),('X25',0x1021,0xFFFF,True,True,0xFFFF),('IBM FFFF inv',0x8005,0xFFFF,False,False,0xFFFF)]:
        c=crc16(body,poly,init,ri,ro,xo)
        if c.to_bytes(2,'big')==got or c.to_bytes(2,'little')==got:
            print('CRC MATCH',name,'over',n,'bytes',body.hex(' '),'crc',got.hex())
