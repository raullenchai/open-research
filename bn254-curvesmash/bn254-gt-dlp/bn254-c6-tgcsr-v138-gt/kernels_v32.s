.arch armv8.7-a+ls64
.text
.macro K_LPA p
.La0_\p:
adds x0,x7,x20
b.mi .Lb0_\p
.Ln0_\p:
ldadd x22,xzr,[x0]
.La1_\p:
adds x1,x0,x20
b.mi .Lb1_\p
.Ln1_\p:
ldadd x22,xzr,[x1]
.La2_\p:
adds x2,x1,x20
b.mi .Lb2_\p
.Ln2_\p:
ldadd x22,xzr,[x2]
.La3_\p:
adds x3,x2,x20
b.mi .Lb3_\p
.Ln3_\p:
ldadd x22,xzr,[x3]
.La4_\p:
adds x4,x3,x20
b.mi .Lb4_\p
.Ln4_\p:
ldadd x22,xzr,[x4]
.La5_\p:
adds x5,x4,x20
b.mi .Lb5_\p
.Ln5_\p:
ldadd x22,xzr,[x5]
.La6_\p:
adds x6,x5,x20
b.mi .Lb6_\p
.Ln6_\p:
ldadd x22,xzr,[x6]
.La7_\p:
adds x7,x6,x20
b.mi .Lb7_\p
.Ln7_\p:
ldadd x22,xzr,[x7]
st64b x0,[x13]
add x13,x13,#64
.endm
.macro K_LPBE p,q
.Lb0_\p:
sub x0,x0,x12
ldadd x22,xzr,[x0]
add x1,x0,x20
ldadd x22,xzr,[x1]
adds x2,x1,x20
b.pl .Ln2_\p
.Lb2_\p:
sub x2,x2,x12
ldadd x22,xzr,[x2]
add x3,x2,x20
ldadd x22,xzr,[x3]
adds x4,x3,x20
b.pl .Ln4_\p
.Lb4_\p:
sub x4,x4,x12
ldadd x22,xzr,[x4]
add x5,x4,x20
ldadd x22,xzr,[x5]
adds x6,x5,x20
b.pl .Ln6_\p
.Lb6_\p:
sub x6,x6,x12
ldadd x22,xzr,[x6]
add x7,x6,x20
ldadd x22,xzr,[x7]
st64b x0,[x13]
add x13,x13,#64
adds x0,x7,x20
b.pl .Ln0_\q
.endm
.macro K_LPBO p,q
.Lb1_\p:
sub x1,x1,x12
ldadd x22,xzr,[x1]
add x2,x1,x20
ldadd x22,xzr,[x2]
adds x3,x2,x20
b.pl .Ln3_\p
.Lb3_\p:
sub x3,x3,x12
ldadd x22,xzr,[x3]
add x4,x3,x20
ldadd x22,xzr,[x4]
adds x5,x4,x20
b.pl .Ln5_\p
.Lb5_\p:
sub x5,x5,x12
ldadd x22,xzr,[x5]
add x6,x5,x20
ldadd x22,xzr,[x6]
adds x7,x6,x20
b.pl .Ln7_\p
.Lb7_\p:
sub x7,x7,x12
ldadd x22,xzr,[x7]
st64b x0,[x13]
add x13,x13,#64
add x0,x7,x20
ldadd x22,xzr,[x0]
adds x1,x0,x20
b.pl .Ln1_\q
.endm
.macro K_SHU va,wm,wp,pm,t1
smulh \t1,\va,\wp
mul \va,\va,\wm
msub \va,\t1,\pm,\va
.endm
.macro K_SMONT va,vb
mul x12,\va,\vb
smulh x13,\va,\vb
mul x12,x12,x29
smulh x14,x12,x28
sub \va,x13,x14
.endm
.macro K_SHC va,wm,wp,pm,t1,t2
smulh \t1,\va,\wp
mul \va,\va,\wm
msub \va,\t1,\pm,\va
add \t2,\va,\pm
cmp \va,#0
csel \va,\t2,\va,lt
subs \t2,\va,\pm
csel \va,\t2,\va,hs
.endm
.macro K_DH rv
ldadd x1,x0,[x2]
str \rv,[x0]
tbnz x0,#14,.Lds_fl
add x2,x2,x26
.endm
.macro K_BG8_SUB op,a0,a1,a2,a3,a4,a5,a6,a7,b0,b1,b2,b3,b4,b5,b6,b7
subs x19,\a0,\b0
sbcs x20,\a1,\b1
sbcs x21,\a2,\b2
sbcs x22,\a3,\b3
sbcs x23,\a4,\b4
sbcs x24,\a5,\b5
sbcs x25,\a6,\b6
\op x26,\a7,\b7
.endm
.macro K_EXTR8 d0,d1,d2,d3,d4,d5,d6,d7
extr \d0,\d1,\d0,#1
extr \d1,\d2,\d1,#1
extr \d2,\d3,\d2,#1
extr \d3,\d4,\d3,#1
extr \d4,\d5,\d4,#1
extr \d5,\d6,\d5,#1
extr \d6,\d7,\d6,#1
lsr \d7,\d7,#1
.endm
.macro K_TOP k,x30o,spo,up,sp2,sh
//@seg top_\k
seg_top_\k:
.Ltop_\k:
add x30,sp,#\x30o
ldr x0,[sp,#\spo]
ldp x1,x2,[x30,#96]
add x0,x0,#1
cmp x0,x1
b.gt \up
ldrh w9,[sp,#\sp2]
add x10,sp,#\sh,lsl #12
ldrh w9,[x10,x9,lsl #1]
strh w9,[sp,#\sp2]
//@end
.endm
.macro K_BH k,spo
//@seg body_\k
seg_body_\k:
.Lent_\k:
ldr x3,[sp]
tbnz x3,#\k,.Lexact_\k
str x0,[sp,#\spo]
subs x3,x2,x0,lsl #32
cneg x3,x3,mi
ld64b x4,[x30]
subs x3,x3,x4
csel x3,x3,xzr,hi
lsr x3,x3,#13
mul x3,x3,x3
umulh x3,x3,x5
subs x6,x6,x3
b.lo .Ltop_\k
msub x2,x8,x0,x7
.endm
.macro K_BT k,nxt,x30n,sp1,sh1,sp2
stp x6,x7,[x30,#-240]
ldp x12,x13,[x30,#80]
ldp x20,x21,[x30,#128]
madd x12,x0,x20,x12
madd x13,x0,x21,x13
stp x12,x13,[x30,#-176]
umulh x12,x6,x9
ldr x13,[x16,x12,lsl #3]
add x0,x2,x11
sub x0,x0,x13
asr x0,x0,#32
add x1,x2,x10
add x1,x1,x13
asr x1,x1,#32
cmp x0,x1
b.gt .Ltop_\k
stp x1,x2,[x30,#-160]
add x30,sp,#\x30n
ldr x13,[sp,#8]
ldrb w9,[x13,w0,sxtw]
ldrh w12,[sp,#\sp1]
add x13,sp,#\sh1,lsl #12
add x13,x13,x9,lsl #11
ldrh w12,[x13,x12,lsl #1]
strh w12,[sp,#\sp2]
b .Lent_\nxt
//@end
.endm
.macro K_R4B a,b,c,d
smulh x15,\a,x20
msub \a,x15,x19,\a
smulh x15,\b,x10
mul \b,\b,x9
msub \b,x15,x19,\b
smulh x15,\c,x12
mul \c,\c,x11
msub \c,x15,x19,\c
smulh x15,\d,x14
mul \d,\d,x13
msub \d,x15,x19,\d
sub x27,\a,\c
add x28,\a,\c
sub x29,\b,\d
add x21,\b,\d
smulh x15,x21,x23
mul x21,x21,x22
msub x21,x15,x19,x21
add \a,x27,x29
sub \c,x27,x29
add \b,x28,x21
sub \d,x28,x21
.endm
.macro K_R4B_NC a,b,c,d
smulh x15,\b,x10
mul \b,\b,x9
msub \b,x15,x19,\b
smulh x15,\c,x12
mul \c,\c,x11
msub \c,x15,x19,\c
smulh x15,\d,x14
mul \d,\d,x13
msub \d,x15,x19,\d
sub x27,\a,\c
add x28,\a,\c
sub x29,\b,\d
add x21,\b,\d
smulh x15,x21,x23
mul x21,x21,x22
msub x21,x15,x19,x21
add \a,x27,x29
sub \c,x27,x29
add \b,x28,x21
sub \d,x28,x21
.endm
.macro K_R4S0_S a,b,c,d
smulh x16,\a,x20
msub \a,x16,x19,\a
smulh x16,\b,x20
msub \b,x16,x19,\b
smulh x16,\c,x21
madd \c,x16,x19,\c
smulh x16,\d,x21
madd \d,x16,x19,\d
add x12,\a,\c
sub x13,\a,\c
add x14,\b,\d
sub x15,\b,\d
smulh x16,x15,x23
mul x15,x15,x22
msub x15,x16,x19,x15
add \a,x12,x14
sub \c,x12,x14
add \b,x13,x15
sub \d,x13,x15
.endm
K_TOP 11,2624,120,.Lorbit_done,3862,22
K_BH 11,120
ldr x12,[x30,#176]
mneg x7,x12,x0
K_BT 11,10,2368,3862,20,3860
K_TOP 10,2368,112,.Ltop_11,3860,20
K_BH 10,112
ldr x12,[sp,#120]
ldp x13,x14,[x30,#176]
mneg x7,x13,x0
msub x7,x14,x12,x7
K_BT 10,9,2112,3860,18,3858
K_TOP 9,2112,104,.Ltop_10,3858,18
K_BH 9,104
ldp x12,x13,[sp,#112]
ldp x14,x15,[x30,#176]
mneg x7,x14,x0
msub x7,x15,x12,x7
ldr x14,[x30,#192]
msub x7,x14,x13,x7
K_BT 9,8,1856,3858,16,3856
K_TOP 8,1856,96,.Ltop_9,3856,16
K_BH 8,96
ldp x12,x13,[sp,#104]
ldr x14,[sp,#120]
ldp x15,x19,[x30,#176]
mneg x7,x15,x0
msub x7,x19,x12,x7
ldp x15,x19,[x30,#192]
msub x7,x15,x13,x7
msub x7,x19,x14,x7
K_BT 8,7,1600,3856,14,3854
K_TOP 7,1600,88,.Ltop_8,3854,14
K_BH 7,88
ldp x12,x13,[sp,#96]
ldp x14,x15,[sp,#112]
ldp x19,x20,[x30,#176]
mneg x7,x19,x0
msub x7,x20,x12,x7
ldp x19,x20,[x30,#192]
msub x7,x19,x13,x7
msub x7,x20,x14,x7
ldr x19,[x30,#208]
msub x7,x19,x15,x7
K_BT 7,6,1344,3854,12,3852
K_TOP 6,1344,80,.Ltop_7,3852,12
K_BH 6,80
ldp x12,x13,[sp,#88]
ldp x14,x15,[sp,#104]
ldr x19,[sp,#120]
ldp x20,x21,[x30,#176]
mneg x7,x20,x0
msub x7,x21,x12,x7
ldp x20,x21,[x30,#192]
msub x7,x20,x13,x7
msub x7,x21,x14,x7
ldp x20,x21,[x30,#208]
msub x7,x20,x15,x7
msub x7,x21,x19,x7
K_BT 6,5,1088,3852,10,3850
K_TOP 5,1088,72,.Ltop_6,3850,10
K_BH 5,72
ldp x12,x13,[sp,#80]
ldp x14,x15,[sp,#96]
ldp x19,x20,[sp,#112]
ldp x21,x22,[x30,#176]
mneg x7,x21,x0
msub x7,x22,x12,x7
ldp x21,x22,[x30,#192]
msub x7,x21,x13,x7
msub x7,x22,x14,x7
ldp x21,x22,[x30,#208]
msub x7,x21,x15,x7
msub x7,x22,x19,x7
ldr x21,[x30,#224]
msub x7,x21,x20,x7
K_BT 5,4,832,3850,8,3848
K_TOP 4,832,64,.Ltop_5,3848,8
K_BH 4,64
ldp x12,x13,[x30,#80]
ldp x14,x15,[x30,#128]
madd x12,x0,x14,x12
madd x13,x0,x15,x13
stp x12,x13,[x30,#-240]
umulh x12,x6,x9
ldr x13,[x16,x12,lsl #3]
add x0,x2,x11
sub x0,x0,x13
asr x0,x0,#32
add x1,x2,x10
add x1,x1,x13
asr x1,x1,#32
cmp x0,x1
b.gt .Ltop_4
stp x1,x2,[x30,#-224]
ldp x20,x21,[sp,#64]
ldp x22,x23,[sp,#80]
ldp x24,x25,[sp,#96]
ldp x3,x5,[sp,#112]
add x19,x30,#192
ld64b x8,[x19]
mneg x7,x8,x20
msub x7,x9,x21,x7
msub x7,x10,x22,x7
msub x7,x11,x23,x7
msub x7,x12,x24,x7
msub x7,x13,x25,x7
msub x7,x14,x3,x7
msub x7,x15,x5,x7
stp x6,x7,[x30,#-304]
add x30,sp,#512
ldr x11,[sp,#8]
ldrb w9,[x11,w0,sxtw]
ldrh w10,[sp,#3848]
add x11,sp,#6,lsl #12
add x11,x11,x9,lsl #11
ldrh w10,[x11,x10,lsl #1]
strh w10,[sp,#3846]
add x19,x30,#192
ld64b x8,[x19]
mneg x7,x8,x20
msub x7,x9,x21,x7
msub x7,x10,x22,x7
msub x7,x11,x23,x7
msub x7,x12,x24,x7
msub x7,x13,x25,x7
msub x7,x14,x3,x7
msub x7,x15,x5,x7
add x19,x30,#256
ld64b x8,[x19]
mneg x4,x8,x20
msub x4,x9,x21,x4
msub x4,x10,x22,x4
msub x4,x11,x23,x4
msub x4,x12,x24,x4
msub x4,x13,x25,x4
msub x4,x14,x3,x4
msub x4,x15,x5,x4
stp x7,x4,[x30,#40]
b .Lent_3
//@end
K_TOP 3,512,24,.Ltop_4,3846,6
//@seg body_3
seg_body_3:
.Lent_3:
ldr x3,[sp]
tbnz x3,#3,.Lexact_3
str x0,[sp,#24]
subs x3,x2,x0,lsl #32
cneg x3,x3,mi
ld64b x4,[x30]
subs x3,x3,x4
csel x3,x3,xzr,hi
lsr x3,x3,#13
mul x3,x3,x3
umulh x3,x3,x5
subs x6,x6,x3
b.lo .Ltop_3
ldr x23,[x30,#64]
msub x2,x8,x0,x7
msub x7,x11,x0,x9
msub x4,x23,x0,x10
stp x6,x7,[sp,#336]
ldr x9,[x30,#72]
str x4,[sp,#376]
ldp x10,x11,[x30,#80]
ldp x20,x21,[x30,#128]
madd x10,x0,x20,x10
madd x11,x0,x21,x11
stp x10,x11,[sp,#384]
umulh x10,x6,x9
ldr x11,[x16,x10,lsl #3]
ldp x8,x9,[x30,#64]
add x0,x2,x9
sub x0,x0,x11
asr x0,x0,#32
add x1,x2,x8
add x1,x1,x11
asr x1,x1,#32
cmp x0,x1
b.gt .Ltop_3
stp x1,x2,[sp,#304]
ldr x11,[sp,#8]
ldrb w9,[x11,w0,sxtw]
ldrh w10,[sp,#3846]
add x11,sp,#4,lsl #12
add x11,x11,x9,lsl #11
ldrh w10,[x11,x10,lsl #1]
strh w10,[sp,#3844]
ldp x11,x12,[sp,#128]
mov x1,#8
ldr x10,[sp,#408]
b .Lent_2
//@end
//@seg top_2
seg_top_2:
.Ltop_2:
ldr x0,[sp,#16]
ldp x14,x2,[sp,#304]
add x0,x0,#1
cmp x0,x14
b.gt .Ltop_3
ldrh w9,[sp,#3844]
add x7,sp,#4,lsl #12
ldrh w9,[x7,x9,lsl #1]
strh w9,[sp,#3844]
//@end
//@seg body_2
seg_body_2:
.Lent_2:
str x0,[sp,#16]
subs x3,x2,x0,lsl #32
cneg x3,x3,mi
ldp x4,x5,[sp,#320]
subs x3,x3,x4
csel x3,x3,xzr,hi
lsr x3,x3,#13
mul x3,x3,x3
umulh x3,x3,x5
ldp x6,x7,[sp,#336]
subs x6,x6,x3
b.lo .Ltop_2
ldp x8,x9,[sp,#352]
msub x2,x8,x0,x7
ldp x8,x21,[sp,#368]
msub x21,x8,x0,x21
umulh x7,x6,x9
ldr x5,[x16,x7,lsl #3]
ldp x8,x9,[sp,#272]
add x14,x2,x9
sub x14,x14,x5
asr x14,x14,#32
add x3,x2,x8
add x3,x3,x5
asr x3,x3,#32
cmp x14,x3
b.gt .Ltop_2
ldp x8,x9,[sp,#208]
sub x23,x3,x14
madd x7,x23,x8,x9
add x19,x6,x7,lsr #32
subs x3,x2,x14,lsl #32
cneg x4,x3,mi
lsr x4,x4,#13
mul x4,x4,x4
ldp x8,x9,[sp,#224]
umulh x4,x4,x8
sub x19,x19,x4
ldp x8,x30,[sp,#240]
sub x5,x8,x3,lsl #1
mul x7,x5,x9
smulh x8,x5,x9
extr x20,x8,x7,#32
msub x7,x29,x14,x21
ldp x8,x9,[sp,#256]
add x21,x7,x8
add x22,x7,x9
ldp x24,x25,[sp,#384]
ldp x3,x4,[sp,#432]
madd x24,x0,x3,x24
madd x25,x0,x4,x25
ldp x4,x13,[sp,#160]
madd x24,x14,x4,x24
madd x25,x14,x13,x25
ldr x8,[sp,#8]
ldrb w9,[x8,w14,sxtw]
ldrh w3,[sp,#3844]
add x8,sp,#2,lsl #12
add x8,x8,x9,lsl #11
ldrh w14,[x8,x3,lsl #1]
str w14,[sp,#192]
//@end
//@seg k0_body
seg_k0_body:
.Lk0_top:
ldp x10,x15,[sp,#176]
ldr w14,[sp,#192]
ldrh w14,[x15,x14,lsl #1]
str w14,[sp,#192]
ldr x13,[sp,#168]
tbnz x19,#63,.Lk0_skip
umulh x8,x19,x30
ldr x8,[x16,x8,lsl #3]
sub x6,x21,x8
asr x6,x6,#32
add x7,x22,x8
asr x7,x7,#32
subs x0,x7,x6
b.lt .Lk0_skip
madd x2,x6,x26,x24
madd x5,x6,x27,x25
sub x19,x19,x20
add x20,x20,x28
sub x21,x21,x29
sub x22,x22,x29
add x24,x24,x4
add x25,x25,x13
subs x23,x23,#1
//@end
.ifdef FP_TEST
stp x2,x5,[x15],#16
stp x6,x7,[x15],#16
.endif
.Lchord_split:
//@seg wheel_disp4
wheel_disp4:
bfi w6,w14,#23,#3
ldr x8,[x10,w6,sxtw #3]
ldr x9,[x8,w0,uxtw #3]
br x9
//@end
//@seg k0_back
seg_k0_back:
.Lk0_back:
b.pl .Lk0_top
//@end
//@seg k1_exit
seg_k1_exit:
b .Ltop_2
//@end
//@seg chord_chunk
seg_chord_chunk:
.Lchord_chunk:
str x30,[sp,#488]
sbfx x6,x6,#0,#23
stp x10,x14,[sp,#496]
.Lchunk_loop:
add x7,x2,x26,lsl #7
add x8,x5,x27,lsl #7
stp x7,x8,[sp,#448]
sub x7,x0,#128
add x8,x6,#128
stp x7,x8,[sp,#464]
bfi w6,w14,#23,#3
ldr x8,[x10,w6,sxtw #3]
ldr x9,[x8,#6248]
blr x9
ldp x10,x14,[sp,#496]
ldp x2,x5,[sp,#448]
ldp x0,x6,[sp,#464]
cmp x0,#127
b.hi .Lchunk_loop
ldr x30,[sp,#488]
cmp x23,#0
b wheel_disp4
//@end
//@seg k0_skip
seg_k0_skip:
.Lk0_skip:
sub x19,x19,x20
add x20,x20,x28
sub x21,x21,x29
sub x22,x22,x29
add x24,x24,x4
add x25,x25,x13
subs x23,x23,#1
b.pl .Lk0_top
b .Ltop_2
//@end
orbit_done:
.Lorbit_done:
b fp_orbit_done
.Lexact_3:
.Lexact_4:
.Lexact_5:
.Lexact_6:
.Lexact_7:
.Lexact_8:
.Lexact_9:
.Lexact_10:
.Lexact_11:
b fp_exact_node
.global pass0
pass0:
.Lpiece:
ldp  x8,x9,[x0],#16
sxth x10,w8
mul  x11,x10,x20
sbfx x10,x8,#16,#16
madd x11,x10,x21,x11
sbfx x10,x8,#32,#16
madd x11,x10,x22,x11
asr  x10,x8,#48
madd x11,x10,x23,x11
sxth x10,w9
madd x11,x10,x24,x11
sbfx x10,x9,#16,#16
madd x11,x10,x25,x11
add  x11,x11,x26
umulh x12,x11,x27
msub x11,x12,x5,x11
subs x12,x11,x5
csel x11,x12,x11,hs
.Lent:
ldr  x13,[x2],#8
str  x11,[x3,x13,lsl #3]
add  x11,x11,x4
subs x12,x11,x5
csel x11,x12,x11,hs
tbz  x13,#61,.Lent
cmp  x0,x1
b.lo .Lpiece
ret
//@seg chord_enter
chord_enter:
//@end
//@seg wheel_skip1_stub
wheel_skip1_stub:
add x2,x2,x26
add x5,x5,x27
//@end
//@seg emit9_step1
emit9_step1:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
tbnz x0,#15,.Lfl_s1
.Lcont_s1:
add x2,x2,x26
add x5,x5,x27
//@end
//@seg emit9_step2
emit9_step2:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
tbnz x0,#15,.Lfl_s2
.Lcont_s2:
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
//@end
//@seg emit9_step3
emit9_step3:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
tbnz x0,#15,.Lfl_s3
.Lcont_s3:
add x2,x2,x16
add x5,x5,x17
//@end
//@seg emit9_last
emit9_last:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
tbnz x0,#15,.Lfl_last
//@end
.Lcont_last:
b.pl .Lk0_top
b .Ltop_2
//@seg wheel_skip2_stub
wheel_skip2_stub:
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
//@end
//@seg emit8_step1
emit8_step1:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
add x2,x2,x26
add x5,x5,x27
//@end
//@seg emit8_step2
emit8_step2:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
//@end
//@seg emit8_step3
emit8_step3:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
add x2,x2,x16
add x5,x5,x17
//@end
//@seg emit8_last
emit8_last:
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
//@end
b.pl .Lk0_top
b .Ltop_2
//@seg emit8_epoch_flush
emit8_epoch_flush:
mov x29,x30
.Le8f_loop:
ldur x22,[x23,#-64]
ldr x20,[x22]
subs x11,x20,x23
b.eq .Le8f_empty
str x23,[x22]
ldur x14,[x23,#-40]
bl e8_sync_apply
.Le8f_empty:
add x23,x23,x24
cmp x23,x25
b.lo .Le8f_loop
mov x30,x29
ret
//@end
.macro K_E8A sk,sv
ldur x8,[x23,#-64]
ldr x20,[x8]
tst x20,x15
b.eq \sk
sub x11,x20,x23
str x23,[x8]
ldur x14,[x23,#-40]
stp x19,\sv,[sp,#-16]!
bl e8_sync_apply
ldp x19,\sv,[sp],#16
\sk:
add x23,x23,x24
.endm
//@seg emit8_lazy_flush
emit8_lazy_flush:
mov x29,x30
cmp x22,x25
b.hs .Le8l_tail
.Le8l_vec:
ld64b x0,[x22]
add x22,x22,#64
ldr x8,[x0]
ldr x9,[x1]
ldr x10,[x2]
ldr x11,[x3]
ldr x12,[x4]
ldr x13,[x5]
ldr x14,[x6]
ldr x16,[x7]
orr x17,x8,x9
orr x17,x17,x10
orr x17,x17,x11
orr x17,x17,x12
orr x17,x17,x13
orr x17,x17,x14
orr x17,x17,x16
tst x17,x15
b.ne .Le8l_hit
add x23,x23,x24,lsl #3
cmp x22,x25
b.lo .Le8l_vec
b .Le8l_tail
.Le8l_hit:
add x17,x23,x24,lsl #3
.Le8l_hloop:
K_E8A .Le8l_hskip,x17
cmp x23,x17
b.lo .Le8l_hloop
cmp x22,x25
b.lo .Le8l_vec
.Le8l_tail:
cmp x23,x19
b.hs .Le8l_done
K_E8A .Le8l_tskip,x15
b .Le8l_tail
.Le8l_done:
mov x30,x29
ret
//@end
//@seg emit8_apply
e8_sync_apply:
mov x19,x28
add x20,x19,x11
lsr x10,x11,#6
add x12,x19,x10,lsl #6
and x11,x10,#255
sub x13,x26,x11,lsl #5
sub x13,x13,x11,lsl #3
br x13
e8_apply:
.rept 256
ld64b x0,[x19]
add x19,x19,#64
staddb w21,[x0]
staddb w21,[x1]
staddb w21,[x2]
staddb w21,[x3]
staddb w21,[x4]
staddb w21,[x5]
staddb w21,[x6]
staddb w21,[x7]
.endr
e8_apply_end:
cmp x19,x12
b.lo e8_apply
sub x14,x20,x19
sub x13,x27,x14
br x13
.rept 7
ldr x0,[x19],#8
staddb w21,[x0]
.endr
e8_sync_ret:
ret
//@end
//@seg emit_fl_s1
.Lfl_s1:
adr x9,.Lcont_s1
b emit_direct_flush
//@end
.Lfl_s2:
adr x9,.Lcont_s2
b emit_direct_flush
.Lfl_s3:
adr x9,.Lcont_s3
b emit_direct_flush
.Lfl_last:
adr x9,.Lcont_last
b emit_direct_flush
.Lmask0:
.Lchunk128_m0:
.Lchunk128_s0:
.Lchain_entry:
b.pl .Lk0_top
b .Ltop_2
.altmacro
.macro E8 stride
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
.if \stride == 1
add x2,x2,x26
add x5,x5,x27
.elseif \stride == 2
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
.elseif \stride == 3
add x2,x2,x16
add x5,x5,x17
.endif
.endm
.macro E9 stride,id
ldadd x1,x0,[x2]
ldr x3,[x5]
str x3,[x0]
tbnz x0,#15,.Lfl_g_\id
.Lct_g_\id:
.if \stride == 1
add x2,x2,x26
add x5,x5,x27
.elseif \stride == 2
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
.elseif \stride == 3
add x2,x2,x16
add x5,x5,x17
.endif
.endm
.macro E9C id
.Lfl_g_\id:
adr x9,.Lct_g_\id
b emit_direct_flush
.endm
.macro STUB8 sk,pat,nk
e8_s\sk\()_p\pat\()_k\nk:
.if \sk == 1
add x2,x2,x26
add x5,x5,x27
.elseif \sk == 2
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
.endif
.if \pat == 0
.rept \nk - 1
E8 1
.endr
.elseif \pat == 3
.rept \nk - 1
E8 3
.endr
.elseif \pat == 1
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E8 1
.else
E8 2
.endif
.set _k,_k + 1
.endr
.elseif \pat == 2
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E8 2
.else
E8 1
.endif
.set _k,_k + 1
.endr
.endif
E8 0
b.pl .Lk0_top
b .Ltop_2
.endm
.set _gid,0
.macro STUB9 sk,pat,nk
e9_s\sk\()_p\pat\()_k\nk:
.set _s0,_gid
.if \sk == 1
add x2,x2,x26
add x5,x5,x27
.elseif \sk == 2
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
.endif
.if \pat == 0
.rept \nk - 1
E9 1,%_gid
.set _gid,_gid + 1
.endr
.elseif \pat == 3
.rept \nk - 1
E9 3,%_gid
.set _gid,_gid + 1
.endr
.elseif \pat == 1
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E9 1,%_gid
.else
E9 2,%_gid
.endif
.set _gid,_gid + 1
.set _k,_k + 1
.endr
.elseif \pat == 2
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E9 2,%_gid
.else
E9 1,%_gid
.endif
.set _gid,_gid + 1
.set _k,_k + 1
.endr
.endif
E9 0,%_gid
.set _gid,_gid + 1
b.pl .Lk0_top
b .Ltop_2
.set _c,_s0
.rept \nk
E9C %_c
.set _c,_c + 1
.endr
.endm
wheel_skip1_emit8_last:
STUB8 1,0,1
wheel_skip2_emit8_last:
STUB8 2,0,1
wheel_skip1_emit9_last:
STUB9 1,0,1
wheel_skip2_emit9_last:
STUB9 2,0,1
e8_s0_p0: STUB8 0,0,128
e8_s0_p1: STUB8 0,1,86
e8_s0_p2: STUB8 0,2,86
e8_s0_p3: STUB8 0,3,43
e9_s0_p0: STUB9 0,0,128
e9_s0_p1: STUB9 0,1,86
e9_s0_p2: STUB9 0,2,86
e9_s0_p3: STUB9 0,3,43
.set _n,1
.rept 85
STUB8 1,1,%_n
STUB8 1,2,%_n
.set _n,_n + 1
.endr
.set _n,1
.rept 43
STUB8 1,3,%_n
STUB8 2,3,%_n
.set _n,_n + 1
.endr
.set _n,1
.rept 85
STUB9 1,1,%_n
STUB9 1,2,%_n
.set _n,_n + 1
.endr
.set _n,1
.rept 43
STUB9 1,3,%_n
STUB9 2,3,%_n
.set _n,_n + 1
.endr
.macro CHUNK8 sk,pat,nk
c8_s\sk\()_p\pat\()_k\nk:
.if \sk == 1
add x2,x2,x26
add x5,x5,x27
.elseif \sk == 2
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
.endif
.if \pat == 0
.rept \nk - 1
E8 1
.endr
.elseif \pat == 3
.rept \nk - 1
E8 3
.endr
.elseif \pat == 1
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E8 1
.else
E8 2
.endif
.set _k,_k + 1
.endr
.elseif \pat == 2
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E8 2
.else
E8 1
.endif
.set _k,_k + 1
.endr
.endif
E8 0
ret
.endm
.macro CHUNK9 sk,pat,nk
c9_s\sk\()_p\pat\()_k\nk:
.set _s0,_gid
.if \sk == 1
add x2,x2,x26
add x5,x5,x27
.elseif \sk == 2
add x2,x2,x26,lsl #1
add x5,x5,x27,lsl #1
.endif
.if \pat == 0
.rept \nk - 1
E9 1,%_gid
.set _gid,_gid + 1
.endr
.elseif \pat == 3
.rept \nk - 1
E9 3,%_gid
.set _gid,_gid + 1
.endr
.elseif \pat == 1
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E9 1,%_gid
.else
E9 2,%_gid
.endif
.set _gid,_gid + 1
.set _k,_k + 1
.endr
.elseif \pat == 2
.set _k,0
.rept \nk - 1
.if (((\nk - 1) - _k) & 1) == 1
E9 2,%_gid
.else
E9 1,%_gid
.endif
.set _gid,_gid + 1
.set _k,_k + 1
.endr
.endif
E9 0,%_gid
.set _gid,_gid + 1
ret
.set _c,_s0
.rept \nk
E9C %_c
.set _c,_c + 1
.endr
.endm
CHUNK8 0,0,128
CHUNK8 0,1,86
CHUNK8 0,1,85
CHUNK8 1,2,85
CHUNK8 0,3,43
CHUNK8 1,3,43
CHUNK8 2,3,42
CHUNK9 0,0,128
CHUNK9 0,1,86
CHUNK9 0,1,85
CHUNK9 1,2,85
CHUNK9 0,3,43
CHUNK9 1,3,43
CHUNK9 2,3,42
.noaltmacro
//@seg emit_direct_flush
emit_direct_flush:
sub x3,x0,#8,lsl #12
ldr x7,[x3]
cbz x7,.Ledf_dummy
mov x7,#4089
ldr x8,[sp,#480]
str x7,[x3,#8]
str x8,[x3,#16]
stp x28,x30,[sp,#-16]!
mov x0,x3
ldr x28,[sp,#416]
bl e9_spill_push
ldp x28,x30,[sp],#16
br x9
.Ledf_dummy:
add x0,x3,#64
str x0,[x2]
br x9
//@end
//@seg lat_apply_page
apply_page:
ldp x11,x21,[x28]
add x19,x28,#56
add x20,x19,x11,lsl #3
cbz x11,.Lla_ret
lsr x10,x11,#3
and x11,x10,#127
add x12,x19,x10,lsl #6
adr x13,apply_end
sub x13,x13,x11,lsl #5
sub x13,x13,x11,lsl #3
br x13
//@end
//@seg lat_apply
apply:
.rept 128
ld64b x0,[x19]
add x19,x19,#64
staddb w21,[x0]
staddb w21,[x1]
staddb w21,[x2]
staddb w21,[x3]
staddb w21,[x4]
staddb w21,[x5]
staddb w21,[x6]
staddb w21,[x7]
.endr
apply_end:
cmp x19,x12
b.lo apply
cmp x19,x20
b.hs .Lla_ret
.Lla_tail:
ldr x0,[x19],#8
staddb w21,[x0]
cmp x19,x20
b.lo .Lla_tail
.Lla_ret:
mov x4,x19
ret
//@end
//@seg x16_bfi_copy_page
x16_bfi_copy_page:
cbz x11,copy_ret
lsr x12,x11,#3
add x16,x15,x12,lsl #6
and x13,x12,#15
adr x14,copy_end
sub x14,x14,x13,lsl #4
br x14
//@end
//@seg x16_bfi_copy
x16_bfi_copy:
.rept 16
ld64b x0,[x15]
add x15,x15,#64
st64b x0,[x25]
add x25,x25,#64
.endr
copy_end:
cmp x15,x16
b.lo x16_bfi_copy
tbz x11,#2,.Lcp_s2
ldp x0,x1,[x15],#16
stp x0,x1,[x8,#-16]!
ldp x0,x1,[x15],#16
stp x0,x1,[x8,#-16]!
.Lcp_s2:
tbz x11,#1,.Lcp_s1
ldp x0,x1,[x15],#16
stp x0,x1,[x8,#-16]!
.Lcp_s1:
tbz x11,#0,copy_ret
ldr x0,[x15],#8
str x0,[x8,#-8]!
copy_ret:
ret
//@end
//@seg x16_nobfi_pos_pre
seg_x16_nobfi_pos_pre:
sub x15,x23,x22
lsr x15,x15,#6
and x14,x15,#15
adr x13,.Lnobfi_pos_end
sub x13,x13,x14,lsl #6
sub x13,x13,x14,lsl #3
br x13
//@end
//@seg x16_nobfi_pos
seg_x16_nobfi_pos:
.Lnobfi_pos:
.rept 16
ld64b x0,[x22]
add x22,x22,#64
add x0,x10,x0
staddb w19,[x0]
add x1,x10,x1
staddb w19,[x1]
add x2,x10,x2
staddb w19,[x2]
add x3,x10,x3
staddb w19,[x3]
add x4,x10,x4
staddb w19,[x4]
add x5,x10,x5
staddb w19,[x5]
add x6,x10,x6
staddb w19,[x6]
add x7,x10,x7
staddb w19,[x7]
.endr
.Lnobfi_pos_end:
cmp x22,x23
b.lo .Lnobfi_pos
//@end
//@seg x16_nobfi_pos_tail
.Lnobfi_pos_tail:
sub x14,x25,x24
tbz x14,#5,4f
ldp x0,x1,[x24],#16
add x0,x10,x0
staddb w19,[x0]
add x1,x10,x1
staddb w19,[x1]
ldp x0,x1,[x24],#16
add x0,x10,x0
staddb w19,[x0]
add x1,x10,x1
staddb w19,[x1]
4:
tbz x14,#4,5f
ldp x0,x1,[x24],#16
add x0,x10,x0
staddb w19,[x0]
add x1,x10,x1
staddb w19,[x1]
5:
tbz x14,#3,6f
ldr x0,[x24],#8
add x0,x10,x0
staddb w19,[x0]
6:
ret
//@end
.macro K_NBP lbl
sub x5,x23,x22
lsr x5,x5,#3
bic x21,x5,#15
add x21,x22,x21,lsl #3
cmp x22,x21
b.hs \lbl
.endm
.macro K_NB1 cc
ldp x0,x1,[x22],#16
cmp x25,x0
b.\cc 1f
add x2,x10,x0
staddb w19,[x2]
1:
cmp x25,x1
b.\cc 2f
add x3,x10,x1
staddb w19,[x3]
2:
.endm
.macro K_NB2
ldp x0,x1,[x22],#16
lsr x6,x0,x24
sub w6,w6,w25
cmp w6,w26
b.hi 1f
add x2,x10,x0
staddb w19,[x2]
1:
lsr x7,x1,x24
sub w7,w7,w25
cmp w7,w26
b.hi 2f
add x3,x10,x1
staddb w19,[x3]
2:
.endm
//@seg x16_nobfi_bnd1_hi_pre
seg_x16_nobfi_bnd1_hi_pre:
K_NBP .Lnobfi_bnd1_hi_tail
//@end
//@seg x16_nobfi_bnd1_hi
seg_x16_nobfi_bnd1_hi:
.Lnobfi_bnd1_hi:
.rept 8
K_NB1 lo
.endr
cmp x22,x21
b.lo .Lnobfi_bnd1_hi
//@end
//@seg x16_nobfi_bnd1_hi_tail
.Lnobfi_bnd1_hi_tail:
tbz x5,#3,3f
.rept 4
K_NB1 lo
.endr
3:
tbz x5,#2,4f
.rept 2
K_NB1 lo
.endr
4:
tbz x5,#1,5f
K_NB1 lo
5:
tbz x5,#0,6f
ldr x0,[x22],#8
cmp x25,x0
b.lo 6f
add x2,x10,x0
staddb w19,[x2]
6:
ret
//@end
//@seg x16_nobfi_bnd1_lo_pre
seg_x16_nobfi_bnd1_lo_pre:
K_NBP .Lnobfi_bnd1_lo_tail
//@end
//@seg x16_nobfi_bnd1_lo
seg_x16_nobfi_bnd1_lo:
.Lnobfi_bnd1_lo:
.rept 8
K_NB1 hi
.endr
cmp x22,x21
b.lo .Lnobfi_bnd1_lo
//@end
//@seg x16_nobfi_bnd1_lo_tail
.Lnobfi_bnd1_lo_tail:
tbz x5,#3,3f
.rept 4
K_NB1 hi
.endr
3:
tbz x5,#2,4f
.rept 2
K_NB1 hi
.endr
4:
tbz x5,#1,5f
K_NB1 hi
5:
tbz x5,#0,6f
ldr x0,[x22],#8
cmp x25,x0
b.hi 6f
add x2,x10,x0
staddb w19,[x2]
6:
ret
//@end
//@seg x16_nobfi_bnd2_pre
seg_x16_nobfi_bnd2_pre:
K_NBP .Lnobfi_bnd2_tail
//@end
//@seg x16_nobfi_bnd2
seg_x16_nobfi_bnd2:
.Lnobfi_bnd2:
.rept 8
K_NB2
.endr
cmp x22,x21
b.lo .Lnobfi_bnd2
//@end
//@seg x16_nobfi_bnd2_tail
.Lnobfi_bnd2_tail:
tbz x5,#3,3f
.rept 4
K_NB2
.endr
3:
tbz x5,#2,4f
.rept 2
K_NB2
.endr
4:
tbz x5,#1,5f
K_NB2
5:
tbz x5,#0,6f
ldr x0,[x22],#8
lsr x6,x0,x24
sub w6,w6,w25
cmp w6,w26
b.hi 6f
add x2,x10,x0
staddb w19,[x2]
6:
ret
//@end
//@seg init4_u8
init4_u8:
.rept 4
st64b x0,[x20]
add x20,x20,#64
.endr
cmp x20,x28
b.lo init4_u8
ret
//@end
//@seg init8_u8
init8_u8:
.rept 64
st64b x0,[x20]
add x20,x20,#64
.endr
cmp x20,x28
b.lo init8_u8
ret
//@end
//@seg scan8_u8
scan8_u8:
ld64b x0,[x20]
add x20,x20,#64
.rept 63
ld64b x8,[x20]
add x20,x20,#64
orr x0,x0,x8
orr x1,x1,x9
orr x2,x2,x10
orr x3,x3,x11
orr x4,x4,x12
orr x5,x5,x13
orr x6,x6,x14
orr x7,x7,x15
.endr
orr x0,x0,x1
orr x2,x2,x3
orr x4,x4,x5
orr x6,x6,x7
orr x0,x0,x2
orr x4,x4,x6
orr x0,x0,x4
tst x0,x19
b.ne .Lscan8_hit
cmp x20,x28
b.lo scan8_u8
ret
.Lscan8_hit:
ret
//@end
//@seg b1_line
b1_line:
ldp x10,x11,[x1]
ldp x12,x13,[x2]
sbfx x14,x10,#0,#16
mul x15,x14,x12
sbfx x14,x10,#16,#16
madd x15,x14,x13,x15
ldp x12,x13,[x2,#16]
sbfx x14,x10,#32,#16
madd x15,x14,x12,x15
sbfx x14,x10,#48,#16
madd x15,x14,x13,x15
ldp x12,x13,[x2,#32]
sbfx x14,x11,#0,#16
madd x15,x14,x12,x15
sbfx x14,x11,#16,#16
madd x15,x14,x13,x15
add x15,x15,x7
udiv x16,x15,x5
msub x15,x16,x5,x15
ldr x12,[x2]
subs x16,x15,x12
add x17,x16,x5
csel x15,x16,x17,hs
lsl x21,x15,x6
lsl x22,x12,x6
stp x21,x22,[x20]
ret
//@end
//@seg b1_row
b1_row:
ldp x21,x22,[x20]
ldp x23,x24,[x20,#16]
add x21,x21,x22
subs x11,x21,x23
csel x21,x11,x21,hs
str x21,[x20],#32
add x12,x24,x21
ldr x15,[x12,x13]
ldr x16,[x12,x14]
subs x17,x16,x15
b.eq b1_next
adr x28,b1_next
b b1_sync_apply
b1_next:
cmp x20,x27
b.lo b1_row
ret
//@end
//@seg b1_sync_apply
b1_sync_apply:
lsr x10,x17,#6
add x12,x15,x10,lsl #6
and x11,x10,#255
adr x9,b1_apply_end
sub x9,x9,x11,lsl #5
sub x9,x9,x11,lsl #3
br x9
//@end
//@seg b1_apply
b1_apply:
.rept 256
ld64b x0,[x15]
add x15,x15,#64
staddb w29,[x0]
staddb w29,[x1]
staddb w29,[x2]
staddb w29,[x3]
staddb w29,[x4]
staddb w29,[x5]
staddb w29,[x6]
staddb w29,[x7]
.endr
b1_apply_end:
cmp x15,x12
b.lo b1_apply
sub x10,x16,x15
adr x9,b1_sync_ret
sub x9,x9,x10
br x9
.rept 7
ldr x0,[x15],#8
staddb w29,[x0]
.endr
b1_sync_ret:
br x28
//@end
//@seg b1c_row
b1c_row:
ld64b x20,[x11]
add x20,x20,x21
subs x19,x20,x22
csel x20,x19,x20,hs
add x24,x24,x25
subs x19,x24,x26
csel x24,x19,x24,hs
st64b x20,[x11]
add x11,x11,#32
add x12,x23,x20
ldp x15,x16,[x12]
subs x17,x16,x15
b.eq b1c_r1
and x12,x16,#0xffffffffffffffc0
ubfx x19,x17,#6,#8
ldr x13,[x8,x19,lsl #3]
br x13
b1c_r1:
add x11,x11,#32
add x12,x27,x24
ldp x15,x16,[x12]
subs x17,x16,x15
b.eq b1c_next
and x12,x16,#0xffffffffffffffc0
ubfx x19,x17,#6,#8
ldr x13,[x8,x19,lsl #3]
br x13
//@end
//@seg b1c_apply
b1c_apply:
.rept 256
ld64b x0,[x15]
add x15,x15,#64
staddb w29,[x0]
staddb w29,[x1]
staddb w29,[x2]
staddb w29,[x3]
staddb w29,[x4]
staddb w29,[x5]
staddb w29,[x6]
staddb w29,[x7]
.endr
b1c_apply_end:
cmp x15,x12
b.lo b1c_apply
sub x14,x16,x15
ldr x13,[x9,x14]
br x13
b1c_t7:
ldp x0,x1,[x15],#16
staddb w29,[x0]
staddb w29,[x1]
b1c_t5:
ldp x0,x1,[x15],#16
staddb w29,[x0]
staddb w29,[x1]
b1c_t3:
ldp x0,x1,[x15],#16
staddb w29,[x0]
staddb w29,[x1]
b1c_t1:
ldr x0,[x15],#8
staddb w29,[x0]
tbnz x11,#5,b1c_r1
cmp x11,x10
b.lo b1c_row
ret
b1c_t6:
ldp x0,x1,[x15],#16
staddb w29,[x0]
staddb w29,[x1]
b1c_t4:
ldp x0,x1,[x15],#16
staddb w29,[x0]
staddb w29,[x1]
b1c_t2:
ldp x0,x1,[x15],#16
staddb w29,[x0]
staddb w29,[x1]
b1c_t0:
b1c_sync_ret:
tbnz x11,#5,b1c_r1
b1c_next:
cmp x11,x10
b.lo b1c_row
ret
//@end
//@seg delta_b1_copy
delta_b1_copy:
.rept 4
ld64b x0,[x15]
add x15,x15,#64
st64b x0,[x25]
add x25,x25,#64
.endr
delta_b1_copy_end:
cmp x15,x16
b.lo delta_b1_copy
ret
//@end
//@seg delta_b1_copy_tail
delta_b1_copy_tail:
sub x14,x9,x15
tbz x14,#5,1f
ldp x0,x1,[x15],#16
stp x0,x1,[x25],#16
ldp x2,x3,[x15],#16
stp x2,x3,[x25],#16
1:
tbz x14,#4,2f
ldp x0,x1,[x15],#16
stp x0,x1,[x25],#16
2:
tbz x14,#3,3f
ldr x0,[x15],#8
str x0,[x25],#8
3:
tbz x14,#2,4f
ldr w0,[x15],#4
str w0,[x25],#4
4:
ret
//@end
//@seg delta_b1_apply
delta_b1_apply:
.rept 4
ld64b x0,[x19]
add x19,x19,#64
add x22,x22,w0,uxtw
staddb w21,[x22]
add x22,x22,x0,lsr #32
staddb w21,[x22]
add x22,x22,w1,uxtw
staddb w21,[x22]
add x22,x22,x1,lsr #32
staddb w21,[x22]
add x22,x22,w2,uxtw
staddb w21,[x22]
add x22,x22,x2,lsr #32
staddb w21,[x22]
add x22,x22,w3,uxtw
staddb w21,[x22]
add x22,x22,x3,lsr #32
staddb w21,[x22]
add x22,x22,w4,uxtw
staddb w21,[x22]
add x22,x22,x4,lsr #32
staddb w21,[x22]
add x22,x22,w5,uxtw
staddb w21,[x22]
add x22,x22,x5,lsr #32
staddb w21,[x22]
add x22,x22,w6,uxtw
staddb w21,[x22]
add x22,x22,x6,lsr #32
staddb w21,[x22]
add x22,x22,w7,uxtw
staddb w21,[x22]
add x22,x22,x7,lsr #32
staddb w21,[x22]
.endr
delta_b1_apply_end:
cmp x19,x20
b.lo delta_b1_apply
ret
//@end
//@seg delta_b1_apply_tail
delta_b1_apply_tail:
cmp x19,x9
b.hs .Ldb1_done
.Ldb1_tloop:
ldr w0,[x19],#4
add x22,x22,w0,uxtw
staddb w21,[x22]
cmp x19,x9
b.lo .Ldb1_tloop
.Ldb1_done:
ret
//@end
.macro K_MAC ra,rb
mul x14,\ra,\rb
umulh x15,\ra,\rb
adds x11,x11,x14
adcs x12,x12,x15
adc x13,x13,xzr
.endm
.macro K_SH off
str x11,[x2,#\off]
mov x11,x12
mov x12,x13
mov x13,#0
.endm
//@seg mul4_sb
mul4_sb:
ldp x3,x4,[x0]
ldp x5,x6,[x0,#16]
ldp x7,x8,[x1]
ldp x9,x10,[x1,#16]
mul x11,x3,x7
umulh x12,x3,x7
mov x13,#0
str x11,[x2]
mov x11,x12
mov x12,#0
K_MAC x3,x8
K_MAC x4,x7
K_SH 8
K_MAC x3,x9
K_MAC x4,x8
K_MAC x5,x7
K_SH 16
K_MAC x3,x10
K_MAC x4,x9
K_MAC x5,x8
K_MAC x6,x7
K_SH 24
K_MAC x4,x10
K_MAC x5,x9
K_MAC x6,x8
K_SH 32
K_MAC x5,x10
K_MAC x6,x9
str x11,[x2,#40]
mov x11,x12
mov x12,x13
mul x14,x6,x10
umulh x15,x6,x10
adds x11,x11,x14
adc x12,x12,x15
stp x11,x12,[x2,#48]
ret
//@end
//@seg srt_odd_norm8_find
srt_odd_norm8_find:
ldr x3,[x0,x2,lsl #3]
cbnz x3,srt_odd_norm8_mid
add x2,x2,#1
cmp x2,#8
b.lo srt_odd_norm8_find
//@end
//@seg srt_odd_norm8_mid
srt_odd_norm8_mid:
rbit x4,x3
clz x4,x4
mov x5,#64
sub x5,x5,x4
mov x6,#0
//@end
//@seg srt_odd_norm8_shift
srt_odd_norm8_shift:
add x7,x6,x2
cmp x7,#8
b.hs srt_odd_zero_limb
ldr x8,[x0,x7,lsl #3]
lsr x8,x8,x4
add x9,x7,#1
cmp x9,#8
b.hs srt_odd_no_hi
ldr x10,[x0,x9,lsl #3]
lsl x10,x10,x5
tst x4,x4
csel x10,x10,xzr,ne
orr x8,x8,x10
srt_odd_no_hi:
b srt_odd_store
srt_odd_zero_limb:
mov x8,#0
srt_odd_store:
str x8,[x1,x6,lsl #3]
add x6,x6,#1
cmp x6,#8
b.lo srt_odd_norm8_shift
//@end
//@seg inv64_odd
inv64_odd:
mov x1,#1
mov x3,#2
mul x2,x0,x1
sub x2,x3,x2
mul x1,x1,x2
mul x2,x0,x1
sub x2,x3,x2
mul x1,x1,x2
mul x2,x0,x1
sub x2,x3,x2
mul x1,x1,x2
mul x2,x0,x1
sub x2,x3,x2
mul x1,x1,x2
mul x2,x0,x1
sub x2,x3,x2
mul x1,x1,x2
mul x2,x0,x1
sub x2,x3,x2
mul x1,x1,x2
ret
//@end
//@seg cios8_setup
cios8_setup:
ldp x19,x20,[x1]
ldp x21,x22,[x1,#16]
ldp x23,x24,[x1,#32]
ldp x25,x26,[x1,#48]
mov x8,#0
mov x9,#0
mov x10,#0
mov x11,#0
mov x12,#0
mov x13,#0
mov x14,#0
mov x15,#0
mov x16,#0
mov x5,#0
//@end
//@seg cios8_outer_pre
cios8_outer_pre:
ldr x6,[x0,x5,lsl #3]
//@end
.macro K_C8M op,a0,a1,a2,a3,a4,a5,a6,a7
\op x27,x6,x19
adds \a0,\a0,x27
\op x27,x6,x20
adcs \a1,\a1,x27
\op x27,x6,x21
adcs \a2,\a2,x27
\op x27,x6,x22
adcs \a3,\a3,x27
\op x27,x6,x23
adcs \a4,\a4,x27
\op x27,x6,x24
adcs \a5,\a5,x27
\op x27,x6,x25
adcs \a6,\a6,x27
\op x27,x6,x26
adcs \a7,\a7,x27
.endm
.macro K_C8R op,off,d0,s0,d1,s1
ldp x27,x28,[x2,#\off]
\op x29,x6,x27
\op x30,x6,x28
adcs \d0,\s0,x29
adcs \d1,\s1,x30
.endm
//@seg cios8_inner_mul
cios8_inner_mul:
K_C8M mul,x8,x9,x10,x11,x12,x13,x14,x15
adcs x16,x16,xzr
adc x7,xzr,xzr
K_C8M umulh,x9,x10,x11,x12,x13,x14,x15,x16
adc x7,x7,xzr
//@end
//@seg cios8_outer_mid
cios8_outer_mid:
mul x6,x8,x3
//@end
//@seg cios8_inner_red
cios8_inner_red:
ldp x27,x28,[x2]
mul x29,x6,x27
mul x30,x6,x28
adds xzr,x8,x29
adcs x9,x9,x30
K_C8R mul,16,x10,x10,x11,x11
K_C8R mul,32,x12,x12,x13,x13
K_C8R mul,48,x14,x14,x15,x15
adcs x16,x16,xzr
adc x7,x7,xzr
ldp x27,x28,[x2]
umulh x29,x6,x27
umulh x30,x6,x28
adds x8,x9,x29
adcs x9,x10,x30
K_C8R umulh,16,x10,x11,x11,x12
K_C8R umulh,32,x12,x13,x13,x14
K_C8R umulh,48,x14,x15,x15,x16
adc x16,x7,xzr
//@end
//@seg cios8_outer_post
cios8_outer_post:
add x5,x5,#1
cmp x5,#8
b.lo cios8_outer_pre
//@end
//@seg cios8_csub_init
cios8_csub_init:
ldp x27,x28,[x2]
subs x19,x8,x27
sbcs x20,x9,x28
ldp x27,x28,[x2,#16]
sbcs x21,x10,x27
sbcs x22,x11,x28
//@end
//@seg cios8_csub_loop
cios8_csub_loop:
ldp x27,x28,[x2,#32]
sbcs x23,x12,x27
sbcs x24,x13,x28
ldp x27,x28,[x2,#48]
sbcs x25,x14,x27
sbcs x26,x15,x28
//@end
//@seg cios8_csel_init
cios8_csel_init:
sbcs xzr,x16,xzr
csel x8,x19,x8,hs
csel x9,x20,x9,hs
csel x10,x21,x10,hs
csel x11,x22,x11,hs
//@end
//@seg cios8_csel_loop
cios8_csel_loop:
csel x12,x23,x12,hs
csel x13,x24,x13,hs
csel x14,x25,x14,hs
csel x15,x26,x15,hs
stp x8,x9,[x17]
stp x10,x11,[x17,#16]
stp x12,x13,[x17,#32]
stp x14,x15,[x17,#48]
//@end
//@seg bingcd8_io
bingcd8_io:
ldp x0,x1,[x25]
ldp x2,x3,[x25,#16]
ldp x4,x5,[x25,#32]
ldp x6,x7,[x25,#48]
ldp x8,x9,[x26]
ldp x10,x11,[x26,#16]
ldp x12,x13,[x26,#32]
ldp x14,x15,[x26,#48]
stp x0,x1,[x27]
stp x2,x3,[x27,#16]
stp x4,x5,[x27,#32]
stp x6,x7,[x27,#48]
ret
//@end
//@seg bingcd8_chk
bingcd8_loop:
orr x16,x8,x9
orr x17,x10,x11
orr x16,x16,x17
orr x17,x12,x13
orr x16,x16,x17
orr x17,x14,x15
orr x16,x16,x17
cbz x16,bingcd8_done
//@end
//@seg bingcd8_odd_sub
bingcd8_odd_sub:
tbz x8,#0,bingcd8_shr_v
subs x16,x8,x0
sbcs x17,x9,x1
sbcs x19,x10,x2
sbcs x20,x11,x3
sbcs x21,x12,x4
sbcs x22,x13,x5
sbcs x23,x14,x6
sbcs x24,x15,x7
b.hs bingcd8_shr_d
//@end
//@seg bingcd8_swap
bingcd8_swap:
subs x16,x0,x8
sbcs x17,x1,x9
sbcs x19,x2,x10
sbcs x20,x3,x11
sbcs x21,x4,x12
sbcs x22,x5,x13
sbcs x23,x6,x14
sbcs x24,x7,x15
mov x0,x8
mov x1,x9
mov x2,x10
mov x3,x11
mov x4,x12
mov x5,x13
mov x6,x14
mov x7,x15
//@end
//@seg bingcd8_shr_d
bingcd8_shr_d:
extr x8,x17,x16,#1
extr x9,x19,x17,#1
extr x10,x20,x19,#1
extr x11,x21,x20,#1
extr x12,x22,x21,#1
extr x13,x23,x22,#1
extr x14,x24,x23,#1
lsr x15,x24,#1
b bingcd8_loop
//@end
//@seg bingcd8_shr_v
bingcd8_shr_v:
K_EXTR8 x8,x9,x10,x11,x12,x13,x14,x15
b bingcd8_loop
bingcd8_done:
//@end
//@seg hensel_div8_outer
hensel_div8_outer:
ldr x10,[x21,x8,lsl #3]
mul x9,x10,x1
str x9,[x23,x8,lsl #3]
mov x11,#0
mov x12,#0
mov x10,#0
mov x14,#8
sub x14,x14,x8
//@end
//@seg hensel_div8_inner
hensel_div8_inner:
ldr x13,[x22,x10,lsl #3]
add x15,x8,x10
ldr x16,[x21,x15,lsl #3]
mul x17,x9,x13
umulh x7,x9,x13
adds x17,x17,x11
adc x11,x7,xzr
subs x16,x16,x17
cset x7,lo
subs x16,x16,x12
cset x17,lo
orr x12,x7,x17
str x16,[x21,x15,lsl #3]
add x10,x10,#1
cmp x10,x14
b.lo hensel_div8_inner
//@end
//@seg r4_4clamp_inner_tw
seg_r4_4clamp_inner_tw:
.Lr4_inner:
ldr x5,[x0]
ldr x6,[x1]
ldr x7,[x2]
ldr x8,[x3]
ldp x9,x10,[x4],#16
ldp x11,x12,[x4],#16
ldp x13,x14,[x4],#16
smulh x15,x5,x20
msub x5,x15,x19,x5
smulh x15,x6,x10
mul x6,x6,x9
msub x6,x15,x19,x6
smulh x15,x7,x12
mul x7,x7,x11
msub x7,x15,x19,x7
smulh x15,x8,x14
mul x8,x8,x13
msub x8,x15,x19,x8
add x9,x5,x7
sub x10,x5,x7
add x11,x6,x8
sub x12,x6,x8
smulh x15,x12,x23
mul x12,x12,x22
msub x12,x15,x19,x12
add x5,x9,x11
sub x7,x9,x11
add x6,x10,x12
sub x8,x10,x12
str x5,[x0],#8
str x6,[x1],#8
str x7,[x2],#8
str x8,[x3],#8
cmp x0,x24
b.lo .Lr4_inner
//@end
ret
//@seg r4_4clamp_hoist_tw_x2
seg_r4_4clamp_hoist_tw_x2:
.Lr4_hoist:
ldp x5,x16,[x0]
ldp x6,x17,[x1]
ldp x7,x25,[x2]
ldp x8,x26,[x3]
K_R4B x5,x6,x7,x8
K_R4B x16,x17,x25,x26
stp x5,x16,[x0],#16
stp x6,x17,[x1],#16
stp x7,x25,[x2],#16
stp x8,x26,[x3],#16
cmp x0,x24
b.lo .Lr4_hoist
//@end
ret
//@seg r4_4clamp_hoist_tw_x4
seg_r4_4clamp_hoist_tw_x4:
.Lr4_hoist_x4:
.rept 2
ldp x5,x16,[x0]
ldp x6,x17,[x1]
ldp x7,x25,[x2]
ldp x8,x26,[x3]
K_R4B x5,x6,x7,x8
K_R4B x16,x17,x25,x26
stp x5,x16,[x0],#16
stp x6,x17,[x1],#16
stp x7,x25,[x2],#16
stp x8,x26,[x3],#16
.endr
cmp x0,x24
b.lo .Lr4_hoist_x4
//@end
ret
.macro K_S1C a,c
smulh x16,\a,x30
msub \a,x16,x19,\a
smulh x16,\c,x29
mul \c,\c,x28
msub \c,x16,x19,\c
sub \a,\a,\c
add \c,\a,\c,lsl #1
.endm
.macro K_S1N a,c
smulh x16,\c,x29
mul \c,\c,x28
msub \c,x16,x19,\c
sub \a,\a,\c
add \c,\a,\c,lsl #1
.endm
.macro K_R4_S23
st64b x0,[x25]
st64b x8,[x26]
ld64b x0,[x21]
ld64b x8,[x23]
ldp x28,x29,[x27,#24]
smulh x16,x0,x29
mul x0,x0,x28
msub x0,x16,x19,x0
smulh x16,x1,x29
mul x1,x1,x28
msub x1,x16,x19,x1
smulh x16,x2,x29
mul x2,x2,x28
msub x2,x16,x19,x2
smulh x16,x3,x29
mul x3,x3,x28
msub x3,x16,x19,x3
smulh x16,x4,x29
mul x4,x4,x28
msub x4,x16,x19,x4
smulh x16,x5,x29
mul x5,x5,x28
msub x5,x16,x19,x5
smulh x16,x6,x29
mul x6,x6,x28
msub x6,x16,x19,x6
smulh x16,x7,x29
mul x7,x7,x28
msub x7,x16,x19,x7
ldp x28,x29,[x27,#40]
smulh x16,x8,x29
mul x8,x8,x28
msub x8,x16,x19,x8
smulh x16,x9,x29
mul x9,x9,x28
msub x9,x16,x19,x9
smulh x16,x10,x29
mul x10,x10,x28
msub x10,x16,x19,x10
smulh x16,x11,x29
mul x11,x11,x28
msub x11,x16,x19,x11
smulh x16,x12,x29
mul x12,x12,x28
msub x12,x16,x19,x12
smulh x16,x13,x29
mul x13,x13,x28
msub x13,x16,x19,x13
smulh x16,x14,x29
mul x14,x14,x28
msub x14,x16,x19,x14
smulh x16,x15,x29
mul x15,x15,x28
msub x15,x16,x19,x15
ldp x28,x29,[x27,#56]
sub x0,x0,x8
add x8,x0,x8,lsl #1
smulh x16,x8,x29
mul x8,x8,x28
msub x8,x16,x19,x8
sub x1,x1,x9
add x9,x1,x9,lsl #1
smulh x16,x9,x29
mul x9,x9,x28
msub x9,x16,x19,x9
sub x2,x2,x10
add x10,x2,x10,lsl #1
smulh x16,x10,x29
mul x10,x10,x28
msub x10,x16,x19,x10
sub x3,x3,x11
add x11,x3,x11,lsl #1
smulh x16,x11,x29
mul x11,x11,x28
msub x11,x16,x19,x11
sub x4,x4,x12
add x12,x4,x12,lsl #1
smulh x16,x12,x29
mul x12,x12,x28
msub x12,x16,x19,x12
sub x5,x5,x13
add x13,x5,x13,lsl #1
smulh x16,x13,x29
mul x13,x13,x28
msub x13,x16,x19,x13
sub x6,x6,x14
add x14,x6,x14,lsl #1
smulh x16,x14,x29
mul x14,x14,x28
msub x14,x16,x19,x14
sub x7,x7,x15
add x15,x7,x15,lsl #1
smulh x16,x15,x29
mul x15,x15,x28
msub x15,x16,x19,x15
st64b x8,[x17]
ld64b x8,[x25]
sub x8,x8,x0
add x0,x8,x0,lsl #1
sub x9,x9,x1
add x1,x9,x1,lsl #1
sub x10,x10,x2
add x2,x10,x2,lsl #1
sub x11,x11,x3
add x3,x11,x3,lsl #1
sub x12,x12,x4
add x4,x12,x4,lsl #1
sub x13,x13,x5
add x5,x13,x5,lsl #1
sub x14,x14,x6
add x6,x14,x6,lsl #1
sub x15,x15,x7
add x7,x15,x7,lsl #1
st64b x0,[x20]
add x20,x20,#64
st64b x8,[x22]
add x22,x22,#64
ld64b x0,[x26]
ld64b x8,[x17]
sub x0,x0,x8
add x8,x0,x8,lsl #1
sub x1,x1,x9
add x9,x1,x9,lsl #1
sub x2,x2,x10
add x10,x2,x10,lsl #1
sub x3,x3,x11
add x11,x3,x11,lsl #1
sub x4,x4,x12
add x12,x4,x12,lsl #1
sub x5,x5,x13
add x13,x5,x13,lsl #1
sub x6,x6,x14
add x14,x6,x14,lsl #1
sub x7,x7,x15
add x15,x7,x15,lsl #1
st64b x8,[x21]
add x21,x21,#64
st64b x0,[x23]
add x23,x23,#64
.endm
//@seg r4_4clamp_hoist_tw_x8
seg_r4_4clamp_hoist_tw_x8:
.Lr4_hoist_x8:
ldp x28,x29,[x27]
ld64b x0,[x20]
ld64b x8,[x22]
K_S1C x0,x8
K_S1C x1,x9
K_S1C x2,x10
K_S1C x3,x11
K_S1C x4,x12
K_S1C x5,x13
K_S1C x6,x14
K_S1C x7,x15
K_R4_S23
cmp x20,x24
b.lo .Lr4_hoist_x8
//@end
ret
//@seg r4_4clamp_hoist_tw_x16
seg_r4_4clamp_hoist_tw_x16:
.Lr4_hoist_x16:
.rept 2
ldp x28,x29,[x27]
ld64b x0,[x20]
ld64b x8,[x22]
K_S1C x0,x8
K_S1C x1,x9
K_S1C x2,x10
K_S1C x3,x11
K_S1C x4,x12
K_S1C x5,x13
K_S1C x6,x14
K_S1C x7,x15
K_R4_S23
.endr
cmp x20,x24
b.lo .Lr4_hoist_x16
//@end
ret
//@seg r4_noclamp_hoist_tw_x2
seg_r4_noclamp_hoist_tw_x2:
.Lr4_nc_x2:
ldp x5,x16,[x0]
ldp x6,x17,[x1]
ldp x7,x25,[x2]
ldp x8,x26,[x3]
K_R4B_NC x5,x6,x7,x8
K_R4B_NC x16,x17,x25,x26
stp x5,x16,[x0],#16
stp x6,x17,[x1],#16
stp x7,x25,[x2],#16
stp x8,x26,[x3],#16
cmp x0,x24
b.lo .Lr4_nc_x2
//@end
ret
//@seg r4_noclamp_hoist_tw_x4
seg_r4_noclamp_hoist_tw_x4:
.Lr4_nc_x4:
.rept 2
ldp x5,x16,[x0]
ldp x6,x17,[x1]
ldp x7,x25,[x2]
ldp x8,x26,[x3]
K_R4B_NC x5,x6,x7,x8
K_R4B_NC x16,x17,x25,x26
stp x5,x16,[x0],#16
stp x6,x17,[x1],#16
stp x7,x25,[x2],#16
stp x8,x26,[x3],#16
.endr
cmp x0,x24
b.lo .Lr4_nc_x4
//@end
ret
//@seg r4_noclamp_hoist_tw_x8
seg_r4_noclamp_hoist_tw_x8:
.Lr4_nc_x8:
ldp x28,x29,[x27]
ld64b x0,[x20]
ld64b x8,[x22]
K_S1N x0,x8
K_S1N x1,x9
K_S1N x2,x10
K_S1N x3,x11
K_S1N x4,x12
K_S1N x5,x13
K_S1N x6,x14
K_S1N x7,x15
K_R4_S23
cmp x20,x24
b.lo .Lr4_nc_x8
//@end
ret
//@seg r4_noclamp_hoist_tw_x16
seg_r4_noclamp_hoist_tw_x16:
.Lr4_nc_x16:
.rept 2
ldp x28,x29,[x27]
ld64b x0,[x20]
ld64b x8,[x22]
K_S1N x0,x8
K_S1N x1,x9
K_S1N x2,x10
K_S1N x3,x11
K_S1N x4,x12
K_S1N x5,x13
K_S1N x6,x14
K_S1N x7,x15
K_R4_S23
.endr
cmp x20,x24
b.lo .Lr4_nc_x16
//@end
ret
//@seg r4_s0_signed_x4
seg_r4_s0_signed_x4:
.Lr4_s0s:
.rept 2
ld64b x4,[x0]
K_R4S0_S x4,x5,x6,x7
K_R4S0_S x8,x9,x10,x11
st64b x4,[x0]
add x0,x0,#64
.endr
cmp x0,x1
b.lo .Lr4_s0s
//@end
ret
//@seg r2_s0_fwd_ls64
seg_r2_s0_fwd_ls64:
.Lr2_s0f:
ld64b x4,[x0]
add x20,x4,x5
sub x21,x4,x5
add x22,x6,x7
sub x23,x6,x7
add x24,x8,x9
sub x25,x8,x9
add x26,x10,x11
sub x27,x10,x11
st64b x20,[x0]
add x0,x0,#64
cmp x0,x1
b.lo .Lr2_s0f
//@end
ret
//@seg r2_s0_inv_ls64
seg_r2_s0_inv_ls64:
.Lr2_s0i:
ld64b x4,[x0]
smulh x15,x4,x28
msub x4,x15,x19,x4
smulh x15,x5,x29
madd x5,x15,x19,x5
smulh x15,x6,x28
msub x6,x15,x19,x6
smulh x15,x7,x29
madd x7,x15,x19,x7
smulh x15,x8,x28
msub x8,x15,x19,x8
smulh x15,x9,x29
madd x9,x15,x19,x9
smulh x15,x10,x28
msub x10,x15,x19,x10
smulh x15,x11,x29
madd x11,x15,x19,x11
add x20,x4,x5
sub x21,x4,x5
add x22,x6,x7
sub x23,x6,x7
add x24,x8,x9
sub x25,x8,x9
add x26,x10,x11
sub x27,x10,x11
st64b x20,[x0]
add x0,x0,#64
cmp x0,x1
b.lo .Lr2_s0i
//@end
ret
.macro K_R4S0
ldp x5,x6,[x0]
ldp x7,x8,[x0,#16]
add x9,x5,x7
subs x15,x9,x20
csel x9,x15,x9,hs
add x10,x5,x20
sub x10,x10,x7
subs x15,x10,x20
csel x10,x15,x10,hs
add x11,x6,x8
subs x15,x11,x20
csel x11,x15,x11,hs
add x12,x6,x20
sub x12,x12,x8
umulh x15,x12,x23
mul x12,x12,x22
msub x12,x15,x19,x12
add x5,x9,x11
add x7,x9,x20
sub x7,x7,x11
add x6,x10,x12
add x8,x10,x20
sub x8,x8,x12
stp x5,x6,[x0],#16
stp x7,x8,[x0],#16
.endm
//@seg r4_s0
seg_r4_s0:
.Lr4_s0:
K_R4S0
cmp x0,x24
b.lo .Lr4_s0
//@end
ret
//@seg r4_s0_x2
seg_r4_s0_x2:
.Lr4_s0_x2:
.rept 2
K_R4S0
.endr
cmp x0,x24
b.lo .Lr4_s0_x2
//@end
ret
//@seg r2_s0_x2
seg_r2_s0_x2:
.Lr2_s0:
ldp x5,x6,[x0]
ldp x7,x8,[x0,#16]
add x9,x5,x6
add x10,x5,x20
sub x10,x10,x6
add x11,x7,x8
add x12,x7,x20
sub x12,x12,x8
stp x9,x10,[x0],#16
stp x11,x12,[x0],#16
cmp x0,x24
b.lo .Lr2_s0
//@end
ret
.macro K_S5 va,wm,wp
umulh x15,\va,\wp
mul \va,\va,\wm
msub \va,x15,x19,\va
.endm
.macro K_C2 va
subs x15,\va,x20
csel \va,x15,\va,hs
.endm
//@seg r3_shoup_bfly
seg_r3_shoup_bfly:
.Lr3_loop:
ldr x5,[x0]
ldr x6,[x1]
ldr x7,[x2]
ldp x8,x9,[x3],#16
ldp x10,x11,[x3],#16
K_C2 x5
K_S5 x6,x8,x9
K_S5 x7,x10,x11
add x12,x6,x7
K_C2 x12
add x13,x6,x20
sub x13,x13,x7
umulh x15,x12,x22
mul x14,x12,x21
msub x14,x15,x19,x14
K_S5 x13,x23,x25
add x14,x5,x14
K_C2 x14
add x5,x5,x12
add x6,x14,x13
add x7,x14,x20
sub x7,x7,x13
str x5,[x0],#8
str x6,[x1],#8
str x7,[x2],#8
cmp x0,x24
b.lo .Lr3_loop
//@end
ret
//@seg r5_shoup_bfly
seg_r5_shoup_bfly:
.Lr5_loop:
ldr x6,[x0]
ldr x7,[x1]
ldr x8,[x2]
ldr x9,[x3]
ldr x10,[x4]
ldp x11,x12,[x5],#16
ldp x13,x14,[x5],#16
K_C2 x6
K_S5 x7,x11,x12
K_S5 x8,x13,x14
ldp x11,x12,[x5],#16
ldp x13,x14,[x5],#16
K_S5 x9,x11,x12
K_S5 x10,x13,x14
add x11,x7,x10
K_C2 x11
add x12,x8,x9
K_C2 x12
add x13,x7,x20
sub x13,x13,x10
K_C2 x13
add x14,x8,x20
sub x14,x14,x9
K_C2 x14
add x16,x11,x12
K_C2 x16
add x17,x11,x20
sub x17,x17,x12
add x22,x13,x14
add x7,x6,x16
str x7,[x0],#8
ldp x25,x26,[x21,#0]
K_S5 x16,x25,x26
ldp x25,x26,[x21,#16]
K_S5 x17,x25,x26
add x16,x6,x16
K_C2 x16
add x27,x16,x17
K_C2 x27
add x28,x16,x20
sub x28,x28,x17
K_C2 x28
ldp x25,x26,[x21,#32]
K_S5 x22,x25,x26
ldp x25,x26,[x21,#48]
K_S5 x13,x25,x26
ldp x25,x26,[x21,#64]
K_S5 x14,x25,x26
add x29,x22,x13
K_C2 x29
add x23,x22,x14
K_C2 x23
add x7,x27,x29
add x10,x27,x20
sub x10,x10,x29
add x8,x28,x23
add x9,x28,x20
sub x9,x9,x23
str x7,[x1],#8
str x8,[x2],#8
str x9,[x3],#8
str x10,[x4],#8
cmp x0,x24
b.lo .Lr5_loop
//@end
ret
//@seg r3_shoup_signed
seg_r3_shoup_signed:
.Lr3s_loop:
ldr x5,[x0]
ldr x6,[x1]
ldr x7,[x2]
ldp x8,x9,[x3],#16
ldp x10,x11,[x3],#16
smulh x15,x5,x20
msub x5,x15,x19,x5
K_SHU x6,x8,x9,x19,x15
K_SHU x7,x10,x11,x19,x15
add x12,x6,x7
sub x13,x6,x7
smulh x15,x12,x22
mul x14,x12,x21
msub x14,x15,x19,x14
K_SHU x13,x23,x25,x19,x15
add x14,x5,x14
add x5,x5,x12
add x6,x14,x13
sub x7,x14,x13
str x5,[x0],#8
str x6,[x1],#8
str x7,[x2],#8
cmp x0,x24
b.lo .Lr3s_loop
//@end
ret
//@seg r5_shoup_signed
seg_r5_shoup_signed:
.Lr5s_loop:
ldr x6,[x0]
ldr x7,[x1]
ldr x8,[x2]
ldr x9,[x3]
ldr x10,[x4]
ldp x11,x12,[x5],#16
ldp x13,x14,[x5],#16
smulh x15,x6,x20
msub x6,x15,x19,x6
K_SHU x7,x11,x12,x19,x15
K_SHU x8,x13,x14,x19,x15
ldp x11,x12,[x5],#16
ldp x13,x14,[x5],#16
K_SHU x9,x11,x12,x19,x15
K_SHU x10,x13,x14,x19,x15
add x11,x7,x10
add x12,x8,x9
sub x13,x7,x10
sub x14,x8,x9
add x16,x11,x12
sub x17,x11,x12
add x22,x13,x14
add x7,x6,x16
str x7,[x0],#8
ldp x25,x26,[x21,#0]
K_SHU x16,x25,x26,x19,x15
ldp x25,x26,[x21,#16]
K_SHU x17,x25,x26,x19,x15
add x16,x6,x16
add x27,x16,x17
sub x28,x16,x17
ldp x25,x26,[x21,#32]
K_SHU x22,x25,x26,x19,x15
ldp x25,x26,[x21,#48]
K_SHU x13,x25,x26,x19,x15
ldp x25,x26,[x21,#64]
K_SHU x14,x25,x26,x19,x15
add x29,x22,x13
add x23,x22,x14
add x7,x27,x29
sub x10,x27,x29
add x8,x28,x23
sub x9,x28,x23
str x7,[x1],#8
str x8,[x2],#8
str x9,[x3],#8
str x10,[x4],#8
cmp x0,x24
b.lo .Lr5s_loop
//@end
ret
//@seg ntt_pwise_mont
seg_ntt_pwise_mont:
.Lpw_loop:
ld64b x4,[x0]
add x0,x0,#64
ld64b x20,[x1]
add x1,x1,#64
K_SMONT x4,x20
K_SMONT x5,x21
K_SMONT x6,x22
K_SMONT x7,x23
K_SMONT x8,x24
K_SMONT x9,x25
K_SMONT x10,x26
K_SMONT x11,x27
st64b x4,[x2]
add x2,x2,#64
cmp x0,x3
b.lo .Lpw_loop
//@end
ret

//@seg ntt2_crt_garner
seg_ntt2_crt_garner:
.Lc2_loop:
ldp x3,x14,[x0],#16
ldp x4,x15,[x1],#16
K_SHC x3,x21,x22,x19,x5,x6
K_SHU x4,x23,x25,x20,x5
sub x8,x4,x3
K_SHC x8,x26,x27,x20,x5,x6
mul x9,x8,x19
umulh x10,x8,x19
adds x9,x9,x3
adc x10,x10,xzr
adds x9,x9,x11
adc x10,x10,x12
and x13,x9,x28
extr x11,x10,x9,#50
lsr x12,x10,#50
K_SHC x14,x21,x22,x19,x5,x6
K_SHU x15,x23,x25,x20,x5
sub x8,x15,x14
K_SHC x8,x26,x27,x20,x5,x6
mul x9,x8,x19
umulh x10,x8,x19
adds x9,x9,x14
adc x10,x10,xzr
adds x9,x9,x11
adc x10,x10,x12
and x16,x9,x28
stp x13,x16,[x2],#16
extr x11,x10,x9,#50
lsr x12,x10,#50
cmp x0,x24
b.lo .Lc2_loop
//@end
ret

//@seg ntt3_crt_garner
seg_ntt3_crt_garner:
.Lc3_loop:
ldr x4,[x0],#8
ldr x5,[x1],#8
ldr x6,[x2],#8
ldp x15,x16,[x14]
K_SHC x4,x15,x16,x19,x7,x8
ldp x15,x16,[x14,#16]
K_SHU x5,x15,x16,x20,x7
ldp x15,x16,[x14,#32]
K_SHU x6,x15,x16,x21,x7
sub x5,x5,x4
K_SHC x5,x22,x23,x20,x7,x8
sub x6,x6,x4
K_SHU x6,x25,x26,x21,x7
sub x6,x6,x5
K_SHC x6,x27,x28,x21,x7,x8
mul x9,x5,x19
umulh x10,x5,x19
adds x9,x9,x4
adc x10,x10,xzr
mul x7,x6,x29
umulh x8,x6,x29
adds x9,x9,x7
adcs x10,x10,x8
adc x11,xzr,xzr
mul x7,x6,x30
umulh x8,x6,x30
adds x10,x10,x7
adc x11,x11,x8
adds x9,x9,x12
adcs x12,x10,x13
adc x13,x11,xzr
str x9,[x3],#8
cmp x0,x17
b.lo .Lc3_loop
//@end
ret

//@seg desc_zero16
seg_desc_zero16:
.Ldz_loop:
.rept 16
st64b x2,[x0]
add x0,x0,#64
.endr
cmp x0,x1
b.lo .Ldz_loop
//@end
ret
//@seg desc_scan8_u8
seg_desc_scan8_u8:
.Lds_loop:
ld64b x2,[x0]
add x0,x0,#64
.rept 3
ld64b x10,[x0]
add x0,x0,#64
orr x2,x2,x10
orr x3,x3,x11
orr x4,x4,x12
orr x5,x5,x13
orr x6,x6,x14
orr x7,x7,x15
orr x8,x8,x16
orr x9,x9,x17
.endr
orr x2,x2,x3
orr x4,x4,x5
orr x6,x6,x7
orr x8,x8,x9
orr x2,x2,x4
orr x6,x6,x8
orr x2,x2,x6
tst x2,x19
b.ne .Lds_hit
cmp x0,x1
b.lo .Lds_loop
//@end
.Lds_hit:
ret
//@seg desc_sieve_hit8
seg_desc_sieve_hit8:
ld64b x8,[x5]
add x5,x5,#64
K_DH x8
K_DH x9
K_DH x10
K_DH x11
K_DH x12
K_DH x13
K_DH x14
K_DH x15
//@end
.Lds_fl:
ret
//@seg reg_bingcd8_io
seg_reg_bingcd8_io:
ld64b x0,[x28]
ld64b x8,[x29]
orr x16,x8,x9
orr x17,x10,x11
orr x16,x16,x12
orr x17,x17,x13
orr x16,x16,x14
orr x17,x17,x15
orr x16,x16,x17
cbz x16,.Lbg_done_u
//@end
//@seg reg_bingcd8_u_odd_chk
seg_reg_bingcd8_u_odd_chk:
.Lloop_u_odd:
tbz x8,#0,.Lbg_v_even
//@end
//@seg reg_bingcd8_u_odd_ge
seg_reg_bingcd8_u_odd_ge:
K_BG8_SUB sbcs,x8,x9,x10,x11,x12,x13,x14,x15,x0,x1,x2,x3,x4,x5,x6,x7
b.lo .Lbg_u_gt_v
extr x8,x20,x19,#1
extr x9,x21,x20,#1
extr x10,x22,x21,#1
extr x11,x23,x22,#1
extr x12,x24,x23,#1
extr x13,x25,x24,#1
extr x14,x26,x25,#1
lsr x15,x26,#1
orr x16,x8,x9
orr x17,x10,x11
orr x16,x16,x12
orr x17,x17,x13
orr x16,x16,x14
orr x17,x17,x15
orr x16,x16,x17
cbnz x16,.Lloop_u_odd
b .Lbg_done_u
//@end
//@seg reg_bingcd8_u_odd_lt
seg_reg_bingcd8_u_odd_lt:
.Lbg_u_gt_v:
K_BG8_SUB sbc,x0,x1,x2,x3,x4,x5,x6,x7,x8,x9,x10,x11,x12,x13,x14,x15
extr x0,x20,x19,#1
extr x1,x21,x20,#1
extr x2,x22,x21,#1
extr x3,x23,x22,#1
extr x4,x24,x23,#1
extr x5,x25,x24,#1
extr x6,x26,x25,#1
lsr x7,x26,#1
b .Lloop_v_odd
//@end
//@seg reg_bingcd8_v_even
seg_reg_bingcd8_v_even:
.Lbg_v_even:
K_EXTR8 x8,x9,x10,x11,x12,x13,x14,x15
b .Lloop_u_odd
//@end
//@seg reg_bingcd8_v_odd_chk
seg_reg_bingcd8_v_odd_chk:
.Lloop_v_odd:
tbz x0,#0,.Lbg_u_even
//@end
//@seg reg_bingcd8_v_odd_ge
seg_reg_bingcd8_v_odd_ge:
K_BG8_SUB sbcs,x0,x1,x2,x3,x4,x5,x6,x7,x8,x9,x10,x11,x12,x13,x14,x15
b.lo .Lbg_v_gt_u
extr x0,x20,x19,#1
extr x1,x21,x20,#1
extr x2,x22,x21,#1
extr x3,x23,x22,#1
extr x4,x24,x23,#1
extr x5,x25,x24,#1
extr x6,x26,x25,#1
lsr x7,x26,#1
orr x16,x0,x1
orr x17,x2,x3
orr x16,x16,x4
orr x17,x17,x5
orr x16,x16,x6
orr x17,x17,x7
orr x16,x16,x17
cbnz x16,.Lloop_v_odd
b .Lbg_done_v
//@end
//@seg reg_bingcd8_v_odd_lt
seg_reg_bingcd8_v_odd_lt:
.Lbg_v_gt_u:
K_BG8_SUB sbc,x8,x9,x10,x11,x12,x13,x14,x15,x0,x1,x2,x3,x4,x5,x6,x7
extr x8,x20,x19,#1
extr x9,x21,x20,#1
extr x10,x22,x21,#1
extr x11,x23,x22,#1
extr x12,x24,x23,#1
extr x13,x25,x24,#1
extr x14,x26,x25,#1
lsr x15,x26,#1
b .Lloop_u_odd
//@end
//@seg reg_bingcd8_u_even
seg_reg_bingcd8_u_even:
.Lbg_u_even:
K_EXTR8 x0,x1,x2,x3,x4,x5,x6,x7
b .Lloop_v_odd
//@end
//@seg reg_bingcd8_done_u
seg_reg_bingcd8_done_u:
.Lbg_done_u:
st64b x0,[x27]
//@end
ret
//@seg reg_bingcd8_done_v
seg_reg_bingcd8_done_v:
.Lbg_done_v:
st64b x8,[x27]
//@end
ret
.macro K_M5R
ldr x5,[x6],#8
mul x10,x0,x5
mul x11,x1,x5
mul x12,x2,x5
mul x13,x3,x5
mul x14,x4,x5
adds x15,x15,x10
adcs x16,x16,x11
adcs x17,x17,x12
adcs x27,x27,x13
adcs x19,x19,x14
adcs x20,x20,xzr
adc x21,xzr,xzr
umulh x10,x0,x5
umulh x11,x1,x5
umulh x12,x2,x5
umulh x13,x3,x5
umulh x14,x4,x5
adds x16,x16,x10
adcs x17,x17,x11
adcs x27,x27,x12
adcs x19,x19,x13
adcs x20,x20,x14
adc x21,x21,xzr
mul x9,x15,x7
mul x10,x9,x22
mul x11,x9,x23
mul x12,x9,x24
mul x13,x9,x25
mul x14,x9,x26
adds xzr,x15,x10
adcs x15,x16,x11
adcs x16,x17,x12
adcs x17,x27,x13
adcs x27,x19,x14
adcs x19,x20,xzr
adc x20,x21,xzr
umulh x10,x9,x22
umulh x11,x9,x23
umulh x12,x9,x24
umulh x13,x9,x25
umulh x14,x9,x26
adds x15,x15,x10
adcs x16,x16,x11
adcs x17,x17,x12
adcs x27,x27,x13
adcs x19,x19,x14
adc x20,x20,xzr
.endm
//@seg mont5_cios_prologue
seg_mont5_cios:
sub sp,sp,#80
stp x19,x20,[sp,#0]
stp x21,x22,[sp,#16]
stp x23,x24,[sp,#32]
stp x25,x26,[sp,#48]
str x27,[sp,#64]
ldp x0,x1,[x5,#0]
ldp x2,x3,[x5,#16]
ldr x4,[x5,#32]
ldp x22,x23,[x9,#0]
ldp x24,x25,[x9,#16]
ldr x26,[x9,#32]
mov x15,#0
mov x16,#0
mov x17,#0
mov x27,#0
mov x19,#0
mov x20,#0
//@end
//@seg mont5_cios_round
K_M5R
//@end
.rept 4
K_M5R
.endr
//@seg mont5_cios_epilogue
subs x10,x15,x22
sbcs x11,x16,x23
sbcs x12,x17,x24
sbcs x13,x27,x25
sbcs x14,x19,x26
sbcs xzr,x20,xzr
csel x15,x10,x15,hs
csel x16,x11,x16,hs
csel x17,x12,x17,hs
csel x27,x13,x27,hs
csel x19,x14,x19,hs
stp x15,x16,[x8,#0]
stp x17,x27,[x8,#16]
str x19,[x8,#32]
ldp x19,x20,[sp,#0]
ldp x21,x22,[sp,#16]
ldp x23,x24,[sp,#32]
ldp x25,x26,[sp,#48]
ldr x27,[sp,#64]
add sp,sp,#80
ret
//@end
.macro K_M2R ca,cb
mul x11,x7,x6
mul x12,x11,x4
umulh x13,x11,x4
mul x14,x11,x5
umulh x15,x11,x5
adds xzr,x7,x12
adcs x7,x8,x14
adcs x8,x9,xzr
adc x9,\ca,\cb
adds x7,x7,x13
adcs x8,x8,x15
adc x9,x9,xzr
.endm
//@seg mont2_cios
seg_mont2_cios:
mul x7,x0,x2
umulh x8,x0,x2
mul x9,x1,x2
umulh x10,x1,x2
adds x8,x8,x9
adc x9,x10,xzr
K_M2R xzr,xzr
mul x10,x0,x3
umulh x11,x0,x3
mul x12,x1,x3
umulh x13,x1,x3
adds x7,x7,x10
adcs x8,x8,x12
adcs x9,x9,xzr
adc x10,xzr,xzr
adds x8,x8,x11
adcs x9,x9,x13
adc x10,x10,xzr
K_M2R x10,xzr
subs x10,x7,x4
sbcs x11,x8,x5
sbcs xzr,x9,xzr
csel x0,x10,x7,hs
csel x1,x11,x8,hs
ret
//@end
//@seg bingcd_gen_loop
seg_bingcd_gen:
.Lbg_top:
mov x3,x1
mov x4,x2
mov x5,#0
.Lbg_vz:
ldr x6,[x3],#8
orr x5,x5,x6
sub x4,x4,#1
cbnz x4,.Lbg_vz
cbz x5,.Lbg_done
ldr x6,[x1]
tbnz x6,#0,.Lbg_both_odd
sub x4,x2,#1
mov x7,#0
.Lbg_vshr:
ldr x6,[x1,x4,lsl #3]
lsr x8,x6,#1
orr x8,x8,x7
str x8,[x1,x4,lsl #3]
lsl x7,x6,#63
subs x4,x4,#1
b.pl .Lbg_vshr
b .Lbg_top
.Lbg_both_odd:
sub x4,x2,#1
.Lbg_cmp:
ldr x6,[x0,x4,lsl #3]
ldr x7,[x1,x4,lsl #3]
cmp x6,x7
b.ne .Lbg_cmp_ne
subs x4,x4,#1
b.pl .Lbg_cmp
b .Lbg_done
.Lbg_cmp_ne:
b.hs .Lbg_sub_setup
mov x9,x0
mov x0,x1
mov x1,x9
.Lbg_sub_setup:
mov x3,x0
mov x4,x1
mov x5,x2
subs xzr,xzr,xzr
.Lbg_sub:
ldr x6,[x3]
ldr x7,[x4],#8
sbcs x8,x6,x7
str x8,[x3],#8
sub x5,x5,#1
cbnz x5,.Lbg_sub
mov x9,x0
mov x0,x1
mov x1,x9
sub x4,x2,#1
mov x7,#0
b .Lbg_vshr
.Lbg_done:
ret
//@end
//@seg cios_gen_setup
seg_cios_gen:
mov x10,x3
add x11,x4,#2
.Lcg_z:
str xzr,[x10],#8
subs x11,x11,#1
b.ne .Lcg_z
mov x7,#0
//@end
//@seg cios_gen_outer
.Lcg_outer:
ldr x8,[x0,x7,lsl #3]
mov x9,x1
mov x10,x3
mov x11,x4
mov x14,#0
//@end
//@seg cios_gen_mul_inner
.Lcg_mul:
ldr x12,[x9],#8
ldr x13,[x10]
mul x15,x8,x12
umulh x16,x8,x12
adds x15,x15,x14
adc x16,x16,xzr
adds x15,x15,x13
adc x14,x16,xzr
str x15,[x10],#8
subs x11,x11,#1
b.ne .Lcg_mul
//@end
//@seg cios_gen_mid
ldr x13,[x10]
adds x13,x13,x14
str x13,[x10]
adc x17,xzr,xzr
str x17,[x10,#8]
ldr x13,[x3]
mul x8,x13,x5
ldr x12,[x2]
mul x15,x8,x12
umulh x14,x8,x12
adds xzr,x13,x15
adc x14,x14,xzr
add x9,x2,#8
mov x10,x3
sub x11,x4,#1
//@end
//@seg cios_gen_red_inner
.Lcg_red:
ldr x12,[x9],#8
ldr x13,[x10,#8]
mul x15,x8,x12
umulh x16,x8,x12
adds x15,x15,x14
adc x16,x16,xzr
adds x15,x15,x13
adc x14,x16,xzr
str x15,[x10],#8
subs x11,x11,#1
b.ne .Lcg_red
//@end
//@seg cios_gen_outer_end
ldr x13,[x10,#8]
adds x13,x13,x14
str x13,[x10]
ldr x17,[x10,#16]
adc x17,x17,xzr
str x17,[x10,#8]
str xzr,[x10,#16]
add x7,x7,#1
cmp x7,x4
b.lo .Lcg_outer
//@end
//@seg cios_gen_epilogue
mov x9,x2
mov x10,x3
mov x15,x6
mov x11,x4
subs xzr,xzr,xzr
.Lcg_sub:
ldr x13,[x10],#8
ldr x12,[x9],#8
sbcs x16,x13,x12
str x16,[x15],#8
sub x11,x11,#1
cbnz x11,.Lcg_sub
ldr x13,[x10]
sbcs xzr,x13,xzr
b.hs .Lcg_done
mov x10,x3
mov x15,x6
mov x11,x4
.Lcg_cpy:
ldr x13,[x10],#8
str x13,[x15],#8
sub x11,x11,#1
cbnz x11,.Lcg_cpy
.Lcg_done:
ret
//@end
//@seg modinv_gen_loop
seg_modinv_gen:
.Lmi_top:
mov x6,x1
mov x7,x2
mov x8,#0
.Lmi_vz:
ldr x9,[x6],#8
orr x8,x8,x9
sub x7,x7,#1
cbnz x7,.Lmi_vz
cbz x8,.Lmi_done
ldr x9,[x1]
tbnz x9,#0,.Lmi_both_odd
.Lmi_halve:
sub x7,x2,#1
mov x10,#0
.Lmi_vshr:
ldr x9,[x1,x7,lsl #3]
lsr x11,x9,#1
orr x11,x11,x10
str x11,[x1,x7,lsl #3]
lsl x10,x9,#63
subs x7,x7,#1
b.pl .Lmi_vshr
ldr x9,[x4]
mov x10,#0
tbz x9,#0,.Lmi_x2shr_go
mov x6,x4
mov x7,x5
mov x8,x2
adds xzr,xzr,xzr
.Lmi_x2addN:
ldr x9,[x6]
ldr x11,[x7],#8
adcs x9,x9,x11
str x9,[x6],#8
sub x8,x8,#1
cbnz x8,.Lmi_x2addN
adc x10,xzr,xzr
lsl x10,x10,#63
.Lmi_x2shr_go:
sub x7,x2,#1
.Lmi_x2shr:
ldr x9,[x4,x7,lsl #3]
lsr x11,x9,#1
orr x11,x11,x10
str x11,[x4,x7,lsl #3]
lsl x10,x9,#63
subs x7,x7,#1
b.pl .Lmi_x2shr
b .Lmi_top
.Lmi_both_odd:
sub x7,x2,#1
.Lmi_cmp:
ldr x9,[x0,x7,lsl #3]
ldr x10,[x1,x7,lsl #3]
cmp x9,x10
b.ne .Lmi_cmp_ne
subs x7,x7,#1
b.pl .Lmi_cmp
b .Lmi_done
.Lmi_cmp_ne:
b.lo .Lmi_v_ge_u
mov x12,x0
mov x0,x1
mov x1,x12
mov x12,x3
mov x3,x4
mov x4,x12
.Lmi_v_ge_u:
mov x6,x1
mov x7,x0
mov x8,x2
subs xzr,xzr,xzr
.Lmi_vsub:
ldr x9,[x6]
ldr x10,[x7],#8
sbcs x11,x9,x10
str x11,[x6],#8
sub x8,x8,#1
cbnz x8,.Lmi_vsub
mov x6,x4
mov x7,x3
mov x8,x2
subs xzr,xzr,xzr
.Lmi_x2sub:
ldr x9,[x6]
ldr x10,[x7],#8
sbcs x11,x9,x10
str x11,[x6],#8
sub x8,x8,#1
cbnz x8,.Lmi_x2sub
b.hs .Lmi_halve
mov x6,x4
mov x7,x5
mov x8,x2
adds xzr,xzr,xzr
.Lmi_x2fix:
ldr x9,[x6]
ldr x10,[x7],#8
adcs x11,x9,x10
str x11,[x6],#8
sub x8,x8,#1
cbnz x8,.Lmi_x2fix
b .Lmi_halve
.Lmi_done:
ret
//@end
//@seg list_p1
seg_list_p1:
.Llp1:
K_LPA 0
K_LPA 1
K_LPA 2
K_LPA 3
K_LPA 4
K_LPA 5
K_LPA 6
K_LPA 7
K_LPA 8
K_LPA 9
K_LPA 10
K_LPA 11
K_LPA 12
K_LPA 13
K_LPA 14
K_LPA 15
cmp x13,x14
b.lo .Llp1
ret
K_LPBE 0,1
K_LPBE 1,2
K_LPBE 2,3
K_LPBE 3,4
K_LPBE 4,5
K_LPBE 5,6
K_LPBE 6,7
K_LPBE 7,8
K_LPBE 8,9
K_LPBE 9,10
K_LPBE 10,11
K_LPBE 11,12
K_LPBE 12,13
K_LPBE 13,14
K_LPBE 14,15
.Lb0_15:
sub x0,x0,x12
ldadd x22,xzr,[x0]
add x1,x0,x20
ldadd x22,xzr,[x1]
adds x2,x1,x20
b.pl .Ln2_15
.Lb2_15:
sub x2,x2,x12
ldadd x22,xzr,[x2]
add x3,x2,x20
ldadd x22,xzr,[x3]
adds x4,x3,x20
b.pl .Ln4_15
.Lb4_15:
sub x4,x4,x12
ldadd x22,xzr,[x4]
add x5,x4,x20
ldadd x22,xzr,[x5]
adds x6,x5,x20
b.pl .Ln6_15
.Lb6_15:
sub x6,x6,x12
ldadd x22,xzr,[x6]
add x7,x6,x20
ldadd x22,xzr,[x7]
st64b x0,[x13]
add x13,x13,#64
cmp x13,x14
b.lo .Llp1
ret
K_LPBO 0,1
K_LPBO 1,2
K_LPBO 2,3
K_LPBO 3,4
K_LPBO 4,5
K_LPBO 5,6
K_LPBO 6,7
K_LPBO 7,8
K_LPBO 8,9
K_LPBO 9,10
K_LPBO 10,11
K_LPBO 11,12
K_LPBO 12,13
K_LPBO 13,14
K_LPBO 14,15
.Lb1_15:
sub x1,x1,x12
ldadd x22,xzr,[x1]
add x2,x1,x20
ldadd x22,xzr,[x2]
adds x3,x2,x20
b.pl .Ln3_15
.Lb3_15:
sub x3,x3,x12
ldadd x22,xzr,[x3]
add x4,x3,x20
ldadd x22,xzr,[x4]
adds x5,x4,x20
b.pl .Ln5_15
.Lb5_15:
sub x5,x5,x12
ldadd x22,xzr,[x5]
add x6,x5,x20
ldadd x22,xzr,[x6]
adds x7,x6,x20
b.pl .Ln7_15
.Lb7_15:
sub x7,x7,x12
ldadd x22,xzr,[x7]
st64b x0,[x13]
add x13,x13,#64
cmp x13,x14
b.hs .Llp1_done
add x0,x7,x20
ldadd x22,xzr,[x0]
adds x1,x0,x20
b.pl .Ln1_0
b .Lb1_0
.Llp1_done:
ret
//@end
//@seg list_b1_p2
seg_list_b1_p2:
.Llb1:
.rept 32
ld64b x0,[x19]
add x19,x19,#64
ld64b x8,[x20]
add x20,x20,#64
ldadd x22,x16,[x0]
str x8,[x16]
ldadd x22,x16,[x1]
str x9,[x16]
ldadd x22,x16,[x2]
str x10,[x16]
ldadd x22,x16,[x3]
str x11,[x16]
ldadd x22,x16,[x4]
str x12,[x16]
ldadd x22,x16,[x5]
str x13,[x16]
ldadd x22,x16,[x6]
str x14,[x16]
ldadd x22,x16,[x7]
str x15,[x16]
.endr
cmp x19,x21
b.lo .Llb1
ret
//@end
//@seg bcast_ls64
seg_bcast_ls64:
.Lbc64:
.rept 16
ld64b x0,[x19]
add x19,x19,#64
st64b x0,[x20]
add x20,x20,#64
.endr
cmp x19,x21
b.lo .Lbc64
ret
//@end
//@seg b1_row_sec
seg_b1_row_sec:
mov x23,x30
subs x21,x21,#16
b.lo .Lbrs_t
.Lbrs16:
.rept 16
ldp x15,x16,[x19],#16
add x15,x15,x24
add x16,x16,x24
blr x22
.endr
subs x21,x21,#16
b.hs .Lbrs16
.Lbrs_t:
add x21,x21,#16
cbz x21,.Lbrs_done
.Lbrs:
ldp x15,x16,[x19],#16
add x15,x15,x24
add x16,x16,x24
blr x22
subs x21,x21,#1
b.ne .Lbrs
.Lbrs_done:
ret x23
//@end
//@seg e8_owner_drain
.global e8_owner_drain
e8_owner_drain:
ldr x20,[x22]
subs x11,x20,x23
b.eq .Le8d_ret
str x23,[x22]
mov x28,x23
b e8_sync_apply
.Le8d_ret:
ret
//@end
//@seg e9_spill_push
.global e9_spill_push
e9_spill_push:
stp x12,x13,[sp,#-16]!
ldr x12,[x0,#24]
ldr x13,[x28,#8]
add x13,x13,x12,lsl #3
ldr x12,[x13]
str x12,[x0,#32]
str x0,[x13]
ldr x12,[x0,#24]
ldr x13,[x28]
add x0,x13,#16,lsl #12
str x0,[x28]
str x2,[x13]
str x12,[x13,#24]
add x0,x13,#64
str x0,[x2]
ldp x12,x13,[sp],#16
ret
//@end
//@seg e9_owner_drain
.global e9_owner_drain
e9_owner_drain:
ldr x15,[x22]
cbnz x15,.Le9d_work
ldr x20,[x24]
subs x11,x20,x25
b.eq .Le9d_ret
.Le9d_work:
sub sp,sp,#32
stp x29,x30,[sp,#0]
str x21,[sp,#16]
cbz x15,.Le9d_part
str xzr,[x22,#0]
mov x29,x15
.Le9d_loop:
add x28,x29,#8
ldr x29,[x29,#32]
bl apply_page
cbnz x29,.Le9d_loop
.Le9d_part:
ldr x20,[x24]
and x11,x20,#65535
sub x23,x20,x11
add x23,x23,#64
subs x11,x20,x23
b.eq .Le9d_rst
ldr x21,[sp,#16]
mov x28,x23
bl e8_sync_apply
.Le9d_rst:
str x25,[x24]
ldp x29,x30,[sp,#0]
add sp,sp,#32
.Le9d_ret:
ret
//@end

ret
ret
ret

ret
ret
ret
ret
ret

ret

.macro K_AMH b0,b1,b2,b3
ldp x8,x9,[x20]
ldp x10,x11,[x20,#16]
umulh x12,x22,\b0
umulh x13,x22,\b1
umulh x14,x22,\b2
umulh x15,x22,\b3
adds x8,x8,x16
adcs x9,x9,x12
adcs x10,x10,x13
adcs x11,x11,x14
adc x16,x15,xzr
mul x12,x22,\b0
mul x13,x22,\b1
mul x14,x22,\b2
mul x15,x22,\b3
adds x8,x8,x12
adcs x9,x9,x13
adcs x10,x10,x14
adcs x11,x11,x15
adc x16,x16,xzr
stp x8,x9,[x20],#16
stp x10,x11,[x20],#16
.endm
.macro K_SMH b0,b1,b2,b3
ldp x8,x9,[x20]
ldp x10,x11,[x20,#16]
umulh x12,x22,\b0
umulh x13,x22,\b1
umulh x14,x22,\b2
umulh x15,x22,\b3
subs x8,x8,x16
sbcs x9,x9,x12
sbcs x10,x10,x13
sbcs x11,x11,x14
cinc x16,x15,lo
mul x12,x22,\b0
mul x13,x22,\b1
mul x14,x22,\b2
mul x15,x22,\b3
subs x8,x8,x12
sbcs x9,x9,x13
sbcs x10,x10,x14
sbcs x11,x11,x15
cinc x16,x16,lo
stp x8,x9,[x20],#16
stp x10,x11,[x20],#16
.endm
//@seg bareiss_swap_gen
.globl _bareiss_swap_gen
_bareiss_swap_gen:
mov x29,x2
stp x0,x1,[x29,#88]
ldr x25,[x29,#40]
ldr x26,[x29,#48]
ldr x3,[x29,#56]
ldr x4,[x29,#64]
add x27,x25,x3
cmp x4,#0
cinc x27,x27,ne
ldr x28,[x29,#72]
add x24,x28,x27,lsl #3
str xzr,[x29,#104]
ldr x30,[x29,#80]
.Lbsg_p:
mov x20,x28
mov x23,x27
.Lbsg_z2:
cmp x23,#2
b.lo .Lbsg_z1
stp xzr,xzr,[x20],#16
sub x23,x23,#2
b .Lbsg_z2
.Lbsg_z1:
cbz x23,.Lbsg_m1s
str xzr,[x20]
.Lbsg_m1s:
mov x19,#0
.Lbsg_m1l:
ldr x0,[x29,#88]
ldr x22,[x0,x19,lsl #3]
sub x23,x27,x19
cmp x23,x26
csel x23,x26,x23,hi
add x20,x28,x19,lsl #3
ldr x5,[x29,#104]
cbnz x5,.Lbsg_g1
ldr x21,[x29,#0]
b .Lbsg_c1
.Lbsg_g1:
ldr x21,[x29,#16]
.Lbsg_c1:
mov x16,#0
adr x17,.Lbsg_r1
b .Lb_am
.Lbsg_r1:
add x19,x19,#1
cmp x19,x25
b.lo .Lbsg_m1l
ldr x0,[x29,#88]
sub x19,x25,#1
ldr x5,[x0,x19,lsl #3]
tbz x5,#63,.Lbsg_sl1
subs x23,x27,x25
b.le .Lbsg_sl1
add x20,x28,x25,lsl #3
ldr x5,[x29,#104]
cbnz x5,.Lbsg_sg1
ldr x21,[x29,#0]
b .Lbsg_sv1c
.Lbsg_sg1:
ldr x21,[x29,#16]
.Lbsg_sv1c:
adr x17,.Lbsg_sl1
b .Lb_sv
.Lbsg_sl1:
ldr x5,[x29,#104]
cbnz x5,.Lbsg_t2
ldr x3,[x29,#0]
sub x19,x26,#1
ldr x5,[x3,x19,lsl #3]
tbz x5,#63,.Lbsg_t2
subs x23,x27,x26
b.le .Lbsg_t2
add x20,x28,x26,lsl #3
ldr x21,[x29,#88]
adr x17,.Lbsg_t2
b .Lb_sv
.Lbsg_t2:
mov x19,#0
ldr x5,[x29,#104]
cbnz x5,.Lbsg_m2sl
.Lbsg_m2al:
ldr x1,[x29,#96]
ldr x22,[x1,x19,lsl #3]
sub x23,x27,x19
cmp x23,x26
csel x23,x26,x23,hi
add x20,x28,x19,lsl #3
ldr x21,[x29,#8]
mov x16,#0
adr x17,.Lbsg_r2a
b .Lb_am
.Lbsg_r2a:
add x19,x19,#1
cmp x19,x25
b.lo .Lbsg_m2al
ldr x1,[x29,#96]
sub x19,x25,#1
ldr x5,[x1,x19,lsl #3]
tbz x5,#63,.Lbsg_sh
subs x23,x27,x25
b.le .Lbsg_sh
add x20,x28,x25,lsl #3
ldr x21,[x29,#8]
adr x17,.Lbsg_sh
b .Lb_sv
.Lbsg_m2sl:
ldr x1,[x29,#96]
ldr x22,[x1,x19,lsl #3]
sub x23,x27,x19
cmp x23,x26
csel x23,x26,x23,hi
add x20,x28,x19,lsl #3
ldr x21,[x29,#0]
mov x16,#0
adr x17,.Lbsg_r2s
b .Lb_sm
.Lbsg_r2s:
add x19,x19,#1
cmp x19,x25
b.lo .Lbsg_m2sl
ldr x1,[x29,#96]
sub x19,x25,#1
ldr x5,[x1,x19,lsl #3]
tbz x5,#63,.Lbsg_sb2
subs x23,x27,x25
b.le .Lbsg_sb2
add x20,x28,x25,lsl #3
ldr x21,[x29,#0]
adr x17,.Lbsg_sb2
b .Lb_av
.Lbsg_sb2:
ldr x3,[x29,#0]
sub x19,x26,#1
ldr x5,[x3,x19,lsl #3]
tbz x5,#63,.Lbsg_sh
subs x23,x27,x26
b.le .Lbsg_sh
add x20,x28,x26,lsl #3
ldr x21,[x29,#96]
adr x17,.Lbsg_sh
b .Lb_av
.Lbsg_sh:
ldr x3,[x29,#56]
ldr x4,[x29,#64]
add x21,x28,x3,lsl #3
mov x20,x28
cbz x4,.Lbsg_sh0
mov x5,#64
sub x5,x5,x4
mov x19,x25
ldr x6,[x21],#8
.Lbsg_shl:
ldr x7,[x21],#8
lsr x6,x6,x4
lsl x8,x7,x5
orr x6,x6,x8
str x6,[x20],#8
mov x6,x7
subs x19,x19,#1
b.ne .Lbsg_shl
b .Lbsg_hd
.Lbsg_sh0:
cbz x3,.Lbsg_hd
mov x19,x25
.Lbsg_cp0:
ldr x6,[x21],#8
str x6,[x20],#8
subs x19,x19,#1
b.ne .Lbsg_cp0
.Lbsg_hd:
add x24,x28,x25,lsl #3
mov x19,#0
.Lbsg_hdl:
ldr x7,[x28,x19,lsl #3]
ldr x5,[x29,#32]
mul x22,x7,x5
str x22,[x30,x19,lsl #3]
add x8,x19,#1
cmp x8,x25
b.hs .Lbsg_hdd
ldr x6,[x29,#56]
sub x6,x26,x6
sub x23,x25,x19
cmp x23,x6
csel x23,x6,x23,hi
add x20,x28,x19,lsl #3
ldr x21,[x29,#24]
mov x16,#0
adr x17,.Lbsg_hdr
b .Lb_sm
.Lbsg_hdr:
add x19,x19,#1
b .Lbsg_hdl
.Lbsg_hdd:
add x24,x28,x27,lsl #3
ldr x5,[x29,#104]
cbnz x5,.Lbsg_dn
mov x5,#1
str x5,[x29,#104]
ldr x30,[x29,#96]
b .Lbsg_p
.Lbsg_dn:
ldr x21,[x29,#80]
ldr x20,[x29,#88]
mov x19,x25
.Lbsg_cpa2:
cmp x19,#2
b.lo .Lbsg_cpa1
ldp x6,x7,[x21],#16
stp x6,x7,[x20],#16
sub x19,x19,#2
b .Lbsg_cpa2
.Lbsg_cpa1:
cbz x19,.Lbsg_ret
ldr x6,[x21]
str x6,[x20]
.Lbsg_ret:
ret
.Lb_am:
subs x23,x23,#8
b.lt .Lam_4c
.Lam_8:
ld64b x0,[x21]
add x21,x21,#64
K_AMH x0,x1,x2,x3
K_AMH x4,x5,x6,x7
subs x23,x23,#8
b.ge .Lam_8
.Lam_4c:
adds x23,x23,#8
tbz x23,#2,.Lam_2c
ldp x0,x1,[x21],#16
ldp x2,x3,[x21],#16
K_AMH x0,x1,x2,x3
.Lam_2c:
tbz x23,#1,.Lam_1c
ldp x0,x1,[x21],#16
ldp x8,x9,[x20]
umulh x12,x22,x0
umulh x13,x22,x1
adds x8,x8,x16
adcs x9,x9,x12
adc x16,x13,xzr
mul x12,x22,x0
mul x13,x22,x1
adds x8,x8,x12
adcs x9,x9,x13
adc x16,x16,xzr
stp x8,x9,[x20],#16
.Lam_1c:
tbz x23,#0,.Lam_p
ldr x0,[x21]
ldr x8,[x20]
mul x12,x22,x0
umulh x13,x22,x0
adds x12,x12,x16
adc x16,x13,xzr
adds x8,x8,x12
adc x16,x16,xzr
str x8,[x20],#8
.Lam_p:
cbz x16,.Lam_d
.Lam_pl:
cmp x20,x24
b.hs .Lam_d
ldr x8,[x20]
adds x8,x8,x16
str x8,[x20],#8
cinc x16,xzr,hs
cbnz x16,.Lam_pl
.Lam_d:
br x17
.Lb_sm:
subs x23,x23,#8
b.lt .Lsm_4c
.Lsm_8:
ld64b x0,[x21]
add x21,x21,#64
K_SMH x0,x1,x2,x3
K_SMH x4,x5,x6,x7
subs x23,x23,#8
b.ge .Lsm_8
.Lsm_4c:
adds x23,x23,#8
tbz x23,#2,.Lsm_2c
ldp x0,x1,[x21],#16
ldp x2,x3,[x21],#16
K_SMH x0,x1,x2,x3
.Lsm_2c:
tbz x23,#1,.Lsm_1c
ldp x0,x1,[x21],#16
ldp x8,x9,[x20]
umulh x12,x22,x0
umulh x13,x22,x1
subs x8,x8,x16
sbcs x9,x9,x12
cinc x16,x13,lo
mul x12,x22,x0
mul x13,x22,x1
subs x8,x8,x12
sbcs x9,x9,x13
cinc x16,x16,lo
stp x8,x9,[x20],#16
.Lsm_1c:
tbz x23,#0,.Lsm_p
ldr x0,[x21]
ldr x8,[x20]
mul x12,x22,x0
umulh x13,x22,x0
adds x12,x12,x16
adc x16,x13,xzr
subs x8,x8,x12
cinc x16,x16,lo
str x8,[x20],#8
.Lsm_p:
cbz x16,.Lsm_d
.Lsm_pl:
cmp x20,x24
b.hs .Lsm_d
ldr x8,[x20]
subs x8,x8,x16
str x8,[x20],#8
cinc x16,xzr,lo
cbnz x16,.Lsm_pl
.Lsm_d:
br x17
.Lb_sv:
subs xzr,xzr,xzr
.Lsv_l:
ldr x5,[x21],#8
ldr x8,[x20]
sbcs x8,x8,x5
str x8,[x20],#8
sub x23,x23,#1
cbnz x23,.Lsv_l
br x17
.Lb_av:
adds xzr,xzr,xzr
.Lav_l:
ldr x5,[x21],#8
ldr x8,[x20]
adcs x8,x8,x5
str x8,[x20],#8
sub x23,x23,#1
cbnz x23,.Lav_l
br x17
//@end
//@seg desc_apply_neg
.globl desc_apply_neg
desc_apply_neg:
eor x0,x0,#1
staddb w21,[x0]
//@end

.macro TM4 o,a,b,c,d
\o x8,\a,x19
\o x9,\b,x19
\o x10,\c,x19
\o x11,\d,x19
.endm
.macro TL4 a,b,c,d,h,p,q,r,s
adds \a,\a,\p
adcs \b,\b,\q
adcs \c,\c,\r
adcs \d,\d,\s
adc \h,\h,xzr
.endm
.macro TH4 a,b,c,h
adds \a,\a,x8
adcs \b,\b,x9
adcs \c,\c,x10
adc \h,\h,x11
.endm
//@seg tgcsr_ext32_loop
.globl _tgcsr_ext32_loop
_tgcsr_ext32_loop:
cbz x1,.Lt_r
sub sp,sp,#112
stp x2,x3,[sp]
stp x19,x20,[sp,#16]
stp x21,x22,[sp,#32]
stp x23,x24,[sp,#48]
stp x25,x26,[sp,#64]
stp x27,x28,[sp,#80]
stp x29,x30,[sp,#96]
mov x12,x0
mov x13,x1
.Lt_e:
ldr x9,[x12],#8
ldp x14,x16,[sp]
and x19,x9,#255
lsr x9,x9,#8
add x16,x16,x9,lsl #10
add x15,x14,#1024
mov x17,#16
cmp x19,#4
b.hi .Lt_s
.Lt_4:
ld64b x0,[x16]
add x16,x16,#64
ld64b x20,[x14]
ldp x28,x29,[x15]
.rept 2
adds x0,x0,x0
adcs x1,x1,x1
adcs x2,x2,x2
adcs x3,x3,x3
adds x4,x4,x4
adcs x5,x5,x5
adcs x6,x6,x6
adcs x7,x7,x7
.endr
TL4 x20,x21,x22,x23,x28,x0,x1,x2,x3
TL4 x24,x25,x26,x27,x29,x4,x5,x6,x7
st64b x20,[x14]
add x14,x14,#64
stp x28,x29,[x15],#16
subs x17,x17,#1
b.ne .Lt_4
subs x13,x13,#1
b.ne .Lt_e
b .Lt_d
.Lt_s:
ld64b x0,[x16]
add x16,x16,#64
ld64b x20,[x14]
ldp x28,x29,[x15]
TM4 mul,x0,x1,x2,x3
TL4 x20,x21,x22,x23,x28,x8,x9,x10,x11
TM4 umulh,x0,x1,x2,x3
TH4 x21,x22,x23,x28
TM4 mul,x4,x5,x6,x7
TL4 x24,x25,x26,x27,x29,x8,x9,x10,x11
TM4 umulh,x4,x5,x6,x7
TH4 x25,x26,x27,x29
st64b x20,[x14]
add x14,x14,#64
stp x28,x29,[x15],#16
subs x17,x17,#1
b.ne .Lt_s
subs x13,x13,#1
b.ne .Lt_e
.Lt_d:
ldp x29,x30,[sp,#96]
ldp x27,x28,[sp,#80]
ldp x25,x26,[sp,#64]
ldp x23,x24,[sp,#48]
ldp x21,x22,[sp,#32]
ldp x19,x20,[sp,#16]
add sp,sp,#112
.Lt_r:
ret
//@end
