.arch armv8.7-a+ls64
.text
.set CW,26
.set PB,28
.set CW3,24
.set EB,26
.set NMAXPOS,128
.set KKEY,96
.set OFFKEY,48
.set NF,32-CW
.set PBITS,38-PB
.set NF3,32-CW3
.set EBITS,38-EB
.set E3CELLSH,EBITS+1
.set DIRF1SH,NF+PBITS
.set SLOTN,NMAXPOS+1
.set NULLSLOT,NMAXPOS
.set LASTADD,SLOTN
.set ODDADD,2*SLOTN
.set SPANK,KKEY*3*SLOTN
.set REGBYTES,8*3*SPANK
.set NTWA,(NMAXPOS+2)/3+(NMAXPOS+1)/3
.set NTWS,(NMAXPOS+2)/3
.set NSA1,(NMAXPOS+1)/3+NMAXPOS/3
.set NSS1,(NMAXPOS+1)/3
.set NSS2,NMAXPOS/3
.if (KKEY-3) > (NMAXPOS-1)
.error "KKEY-3 must not exceed NMAXPOS-1"
.endif
.if (OFFKEY % 3) != 0
.error "OFFKEY must be a multiple of 3"
.endif
.if (KKEY % 6) != 0
.error "KKEY must be a multiple of 6"
.endif
.if ((KKEY*3*SLOTN) % 8) != 0
.error "KKEY*3*(NMAXPOS+1) must be a multiple of 8"
.endif
.if (NF+PBITS) > 30
.error "directory index field (NF+PBITS) must be <= 30 bits"
.endif
.if (1<<NF) > 1020
.error "2^NF must be <= 1020 (scratch bytemap)"
.endif
.if (KKEY*(NMAXPOS+2*SLOTN)) > 65535
.error "key constants must fit a 16-bit immediate"
.endif
.altmacro
.set _gid,0
.macro ROWDISP
ld64b x0,[x19]
add x2,x2,x24
add x5,x5,x25
ldr x0,[x9,x0,lsl #3]
br x0
.endm
.macro ROWDISP_ODD
add x2,x6,x24
add x5,x7,x25
ldr x0,[x9,x3,lsl #3]
br x0
.endm
.macro ROWDISP_EVEN
add x19,x19,#64
ld64b x0,[x19]
add x2,x2,x24
add x5,x5,x25
ldr x0,[x9,x0,lsl #3]
br x0
.endm
.macro EB_STEP f,da,ob
.if \da == 1
add x2,x2,x26
.elseif \da == 2
add x2,x2,x26,lsl #1
.elseif \da == 3
add x2,x2,x12
.endif
ldadd x1,x0,[x2]
.if \ob == 0
ldr x28,[x5]
.elseif \ob == 1
ldr x28,[x5,x27]
.elseif \ob == 2
ldr x28,[x5,x11]
.elseif \ob == 3
ldr x28,[x5,x13]
.elseif \ob == 4
ldr x28,[x5,x15]
.elseif \ob == 5
ldr x28,[x5,x17]
.elseif \ob == 6
ldr x28,[x5,x16]
.elseif \ob == 7
ldr x28,[x5,x4]
.elseif \ob == 8
ldr x28,[x5,x27,lsl #3]
.endif
str x28,[x0]
.if \f == 9
E9CHK %_gid
.set _gid,_gid + 1
.endif
.endm
.macro ADV9 fam
.if \fam == 0 || \fam == 2 || \fam == 4 || \fam == 6
add x2,x2,x26
.elseif \fam == 1 || \fam == 5
add x2,x2,x26,lsl #1
.else
add x2,x2,x12
.endif
add x5,x5,x14
.endm
.macro E9CHK id
tbnz x0,#15,.Lpf_\id
.Lpc_\id:
.endm
.macro E9FLUSH id
.Lpf_\id:
adr x10,.Lpc_\id
b pt_flush_sync
.endm
.macro STUBS first,n
.set _c,\first
.rept \n
E9FLUSH %_c
.set _c,_c + 1
.endr
.endm
.macro TAIL ell
.if \ell == 0
ROWDISP_ODD
.elseif \ell == 1
b .Lp_top2
.else
ROWDISP_EVEN
.endif
.endm
.macro LBLT f,ell,fam,k
.Lpt\f\ell\()_\fam\()_\k:
.endm
.macro BLK_FAM f,fam,cnt
.if \fam == 0
.if \cnt >= 1
EB_STEP \f,0,0
.endif
.if \cnt >= 2
EB_STEP \f,1,1
.endif
.if \cnt >= 3
EB_STEP \f,1,2
.endif
.if \cnt >= 4
EB_STEP \f,1,3
.endif
.if \cnt >= 5
EB_STEP \f,1,4
.endif
.if \cnt >= 6
EB_STEP \f,1,5
.endif
.if \cnt >= 7
EB_STEP \f,1,6
.endif
.if \cnt >= 8
EB_STEP \f,1,7
.endif
.if \cnt >= 9
EB_STEP \f,1,8
.endif
.elseif \fam == 1
.if \cnt >= 1
EB_STEP \f,0,0
.endif
.if \cnt >= 2
EB_STEP \f,1,1
.endif
.if \cnt >= 3
EB_STEP \f,2,3
.endif
.if \cnt >= 4
EB_STEP \f,1,4
.endif
.if \cnt >= 5
EB_STEP \f,2,6
.endif
.if \cnt >= 6
EB_STEP \f,1,7
.endif
.elseif \fam == 2
.if \cnt >= 1
EB_STEP \f,0,0
.endif
.if \cnt >= 2
EB_STEP \f,2,2
.endif
.if \cnt >= 3
EB_STEP \f,1,3
.endif
.if \cnt >= 4
EB_STEP \f,2,5
.endif
.if \cnt >= 5
EB_STEP \f,1,6
.endif
.if \cnt >= 6
EB_STEP \f,2,8
.endif
.elseif \fam == 3
.if \cnt >= 1
EB_STEP \f,0,0
.endif
.if \cnt >= 2
EB_STEP \f,3,3
.endif
.if \cnt >= 3
EB_STEP \f,3,6
.endif
.elseif \fam == 4
.if \cnt >= 1
EB_STEP \f,1,1
.endif
.if \cnt >= 2
EB_STEP \f,1,2
.endif
.if \cnt >= 3
EB_STEP \f,2,4
.endif
.if \cnt >= 4
EB_STEP \f,1,5
.endif
.if \cnt >= 5
EB_STEP \f,2,7
.endif
.if \cnt >= 6
EB_STEP \f,1,8
.endif
.elseif \fam == 5
.if \cnt >= 1
EB_STEP \f,1,1
.endif
.if \cnt >= 2
EB_STEP \f,3,4
.endif
.if \cnt >= 3
EB_STEP \f,3,7
.endif
.else
.if \cnt >= 1
EB_STEP \f,2,2
.endif
.if \cnt >= 2
EB_STEP \f,3,5
.endif
.if \cnt >= 3
EB_STEP \f,3,8
.endif
.endif
.endm
.macro RTOWER f,ell,fam,bsz,r,qmax
.set _id0,_gid
.set _q,\qmax
.rept \qmax
LBLT \f,\ell,\fam,%(_q * \bsz + \r)
BLK_FAM \f,\fam,\bsz
ADV9 \fam
.set _q,_q - 1
.endr
LBLT \f,\ell,\fam,\r
BLK_FAM \f,\fam,\r
TAIL \ell
.if \f == 9
STUBS %_id0,%(\qmax * \bsz + \r)
.endif
.endm
.macro FTOW f,ell,fam,bsz,nmax
.set _r,1
.rept \bsz
RTOWER \f,\ell,\fam,\bsz,%_r,%((\nmax - _r) / \bsz)
.set _r,_r + 1
.endr
.endm
.macro LREFT f,ell,fam,k
.long .Lpt\f\ell\()_\fam\()_\k - ct_base
.endm
.macro CHAFAM f,ell,fam
.set _n,1
.rept NMAXPOS
.if \fam == 0
LREFT \f,\ell,0,%_n
.elseif \fam == 1
.if _n <= NTWA
LREFT \f,\ell,1,%_n
.else
.long 0
.endif
.elseif \fam == 2
.if _n <= NTWA
LREFT \f,\ell,2,%_n
.else
.long 0
.endif
.elseif \fam == 3
.if _n <= NTWS
LREFT \f,\ell,3,%_n
.else
.long 0
.endif
.elseif \fam == 4
.if _n <= NSA1
LREFT \f,\ell,4,%_n
.else
.long 0
.endif
.elseif \fam == 5
.if _n <= NSS1
LREFT \f,\ell,5,%_n
.else
.long 0
.endif
.else
.if _n <= NSS2
LREFT \f,\ell,6,%_n
.else
.long 0
.endif
.endif
.set _n,_n + 1
.endr
.endm
.macro CHAFL f,ell
CHAFAM \f,\ell,0
CHAFAM \f,\ell,1
CHAFAM \f,\ell,2
CHAFAM \f,\ell,3
CHAFAM \f,\ell,4
CHAFAM \f,\ell,5
CHAFAM \f,\ell,6
.endm
.macro CHAINS f,ell
FTOW \f,\ell,0,9,NMAXPOS
FTOW \f,\ell,1,6,NTWA
FTOW \f,\ell,2,6,NTWA
FTOW \f,\ell,3,3,NTWS
FTOW \f,\ell,4,6,NSA1
FTOW \f,\ell,5,3,NSS1
FTOW \f,\ell,6,3,NSS2
.endm
.set O_K1,0
.set O_EK1,8
.set O_GW0,16
.set O_MU10,24
.set O_K0,32
.set O_DA1,40
.set O_DB1,48
.set O_LUT,56
.set O_DA0,64
.set O_DB0,72
.set O_MU21,80
.set O_MU20,88
.set O_DA2,96
.set O_DB2,104
.set O_K2,112
.set O_EK2,120
.set O_AE0,128
.set O_AE1,136
.set O_AE2,144
.set O_FLAV,152
.set O_A0,160
.set O_B0,168
.set O_PTRS,176
.set O_PTR0,184
.set O_DIR,192
.set O_E3,200
.set O_ARENA,208
.set O_ARENAEND,216
.set O_REC,224
.set O_P2,232
.set O_EMPTY,240
.set O_EMPTY3,248
.set O_SCR,256
.set O_GLB,264
.set O_STATUS,272
.set O_TNEG,280
.set O_TDIRP,288
.set O_TMP,296
.set O_SENT,304
.set O_SPSAVE,312
.set O_TPOS,320
.set O_TSLOW,328
.set O_FRAME,336
.set O_CELL0,344
.set O_CELL1,352
.set O_BIN0,360
.set O_BIN1,368
.set G_M3X,0
.set G_MB,8
.set G_TB8,16
.set G_TB9,24
.set G_LANE,32
.set G_SOFL,40
.set G_BAD,48
.set S_BM,0
.set S_BPL,2048
.set S_E3S,4096
.set S_X,262144
.set S_SIZE,524288
.set CELLW,1<<CW
.set NFV,1<<NF
.set PBMAX,(1<<PBITS)-1
.set E3BMAX,1<<EBITS
.set JMIN,-120
.set JMAX,120
.set MBT0,8192
.set MBS1,2048
.set M3XR,4096
.set M3XR0,(3-(M3XR%3))%3
.set MBR0,(3-(MBS1%3))%3
.set MBTM0,(3-(MBT0%3))%3
.set S_BMS,8192
.set G_SCR,56
.set CHK_K1,2*(MBS1-2)-120
.set CHK_KT,(4*(MBT0-3))/3-120
.if CHK_KT < CHK_K1
.set CHK_K1,CHK_KT
.endif
.set FR_MB,128
.set FR_S0,136
.set FR_S1,152
.set FR_S2,168
.set FR_S3,184
.set FR_E3,192
.set FR_M3X,200
.set FR_P2,208
.set FR_MU,256
.set FR_DA1,280
.set FR_DA2,304
.set FR_PTR0,416
.set FR_E3CUR,424
.set FR_PTRS,432
.set FR_L3PIN,440
.set FR_U3,3846
.set L3_AB,80
.set L3_D3,128
//@seg handoff3a
pt_handoff3:
ldp x20,x23,[x30,#L3_AB]
ldp x10,x13,[x30,#L3_D3]
madd x20,x0,x10,x20
madd x23,x0,x13,x23
lsr x10,x6,#EB
ubfx x13,x2,#CW3,#NF3
asr x3,x2,#32
bfi x10,x13,#E3CELLSH,#NF3
ldr x13,[sp,#FR_E3]
ldr x8,[x13,x10,lsl #3]
//@end
//@seg handoff3b
ldr x5,[x8],#8
add x5,x5,x3
//@end
//@seg handoff3c
pt_handoff3c:
add sp,sp,#FR_MU
ld64b x10,[sp]
sub x3,x5,#1
msub x21,x10,x3,x7
msub x22,x12,x3,x4
madd x20,x5,x16,x20
madd x23,x5,x17,x23
ldp x11,x9,[sp,#(FR_M3X-FR_MU)]
ldrh w11,[x11,w5,sxtw #1]
ldrh w12,[sp,#(FR_U3-FR_MU)]
add x11,x11,x12
ldr x30,[x9,x11,lsl #3]
sub x0,sp,#(FR_MU-FR_MB)
ld64b x10,[x0]
//@end
//@seg node_L2
.Lp_top2:
ldr w19,[x8],#4
tbnz w19,#31,.Lp_exit
ld64b x0,[sp]
sub x21,x21,x0
sub x22,x22,x2
asr x0,x21,#32
ubfx x2,x21,#CW,#NF
msub x24,x29,x0,x22
bfxil x19,x24,#CW,#NF
asr x24,x24,#32
bfi x19,x2,#DIRF1SH,#NF
ldr x19,[x1,x19,lsl #3]
add x2,x0,x24,lsl #12
ldrh w2,[x4,w2,sxtw #1]
madd x25,x0,x5,x23
madd x25,x24,x27,x25
madd x24,x24,x26,x20
madd x24,x0,x3,x24
add x20,x20,x6
add x23,x23,x7
ldr x9,[x30,x2]
ldr x30,[x30]
//@end
//@seg row_disp
.Lp_row:
ld64b x0,[x19]
add x2,x2,x24
add x5,x5,x25
ldr x0,[x9,x0,lsl #3]
br x0
//@end
//@seg l3_exit
.Lp_exit:
sub sp,sp,#FR_MU
ldp x16,x17,[sp,#FR_L3PIN]
b pt_l3_next
//@end
//@seg pt_flush_sync
pt_flush_sync:
sub x28,x0,#8,lsl #12
ldr x0,[x28]
cbz x0,.Lpf_dummy
mov x0,#4089
stp x29,x30,[sp,#-16]!
ldr x29,[sp,#(480-FR_MU+16)]
stp x0,x29,[x28,#8]
mov x0,x28
ldr x28,[sp,#(400-FR_MU+16)]
.Lpf_apply:
bl e9_spill_push
ldp x29,x30,[sp],#16
br x10
.Lpf_dummy:
add x0,x28,#64
str x0,[x2]
br x10
//@end
//@seg null_nl
.Lp_null0:
add x2,x6,x24
add x5,x7,x25
ldr x0,[x9,x3,lsl #3]
br x0
//@end
//@seg null_last
.Lp_null1:
b .Lp_top2
//@end
//@seg null_ev
.Lp_null2:
add x19,x19,#64
ld64b x0,[x19]
add x2,x2,x24
add x5,x5,x25
ldr x0,[x9,x0,lsl #3]
br x0
//@end
.ifdef PT_TEST
pt_l3_next:
nop
.endif
//@seg pair_init
pt_pair:
str x30,[x28,#O_SPSAVE]
str x1,[x28,#O_TMP]
ldp x20,x21,[x28,#O_K1]
ldp x22,x23,[x28,#O_GW0]
ldp x2,x25,[x28,#O_K0]
ldp x26,x24,[x28,#O_DB1]
ldr x15,[x28,#O_SCR]
add x3,x0,#1
lsl x3,x3,#PB
sub x3,x3,#1
mov x4,#(1<<38)
cmp x0,#PBMAX
csel x19,x4,x3,eq
lsl x3,x1,#DIRF1SH
orr x3,x3,x0,lsl #NF
ldr x4,[x28,#O_DIR]
add x4,x4,x3,lsl #3
str x4,[x28,#O_TDIRP]
mov x27,#1
lsl x27,x27,#32
mov x16,#NFV
mov x17,#1
mov x3,#S_X
add x9,x15,x3
lsl x0,x1,#CW
sub x5,x27,x2
sub x5,x5,#1
mov x3,#CELLW
add x6,x2,x3
sub x6,x6,#1
mov x7,#0
mov x8,#0
mov x12,#OFFKEY
mov x3,#SPANK
add x14,x12,x3
add x13,x14,x3
mov x10,#0x7fffffffffffffff
mov x11,#0x8000000000000000
//@end
.macro GN_STEP kreg
subs x2,x0,x20
csel x2,x2,xzr,hi
lsr x2,x2,#13
mul x2,x2,x2
umulh x2,x2,x21
subs x3,x19,x2
b.lo .Lgn_done
umulh x4,x3,x22
ldr x4,[x24,x4,lsl #3]
sub x1,x5,x4
add x2,x6,x4
cmp x1,x10
csel x10,x1,x10,lt
cmp x2,x11
csel x11,x2,x11,gt
ubfx x3,x1,#CW,#NF
sub x3,x16,x3
strb w17,[x15,x3]
ubfx x3,x2,#CW,#NF
sub x3,x16,x3
strb w17,[x15,x3]
stp x1,x2,[x9,#-40]!
stp x7,x8,[x9,#16]
str \kreg,[x9,#32]
add x0,x0,x27
add x5,x5,x23
add x6,x6,x23
sub x7,x7,x25
sub x8,x8,x26
.endm
//@seg gen_neg
.Lgn_top:
GN_STEP x12
GN_STEP x13
GN_STEP x14
b .Lgn_top
//@end
//@seg gn_to_gp
.Lgn_done:
str x9,[x28,#O_TNEG]
ldr x1,[x28,#O_TMP]
add x1,x1,#1
lsl x1,x1,#CW
sub x0,x27,x1
add x0,x0,#1
ldr x2,[x28,#O_K0]
sub x5,x27,x2
sub x5,x5,x23
sub x5,x5,#1
mov x3,#CELLW
add x6,x2,x3
sub x6,x6,x23
sub x6,x6,#1
mov x7,x25
mov x8,x26
mov x3,#S_X
add x9,x15,x3
mov x3,#SPANK
add x12,x3,#OFFKEY
add x13,x12,x3
mov x14,#OFFKEY
//@end
.macro GP_STEP kreg
subs x2,x0,x20
csel x2,x2,xzr,hi
lsr x2,x2,#13
mul x2,x2,x2
umulh x2,x2,x21
subs x3,x19,x2
b.lo .Lgp_done
umulh x4,x3,x22
ldr x4,[x24,x4,lsl #3]
sub x1,x5,x4
add x2,x6,x4
cmp x1,x10
csel x10,x1,x10,lt
cmp x2,x11
csel x11,x2,x11,gt
ubfx x3,x1,#CW,#NF
sub x3,x16,x3
strb w17,[x15,x3]
ubfx x3,x2,#CW,#NF
sub x3,x16,x3
strb w17,[x15,x3]
stp x1,x2,[x9],#40
stp x7,x8,[x9,#-24]
str \kreg,[x9,#-8]
add x0,x0,x27
sub x5,x5,x23
sub x6,x6,x23
add x7,x7,x25
add x8,x8,x26
.endm
//@seg gen_pos
.Lgp_top:
GP_STEP x12
GP_STEP x13
GP_STEP x14
b .Lgp_top
//@end
//@seg pair_post
.Lgp_done:
asr x2,x10,#32
asr x3,x11,#32
mov x5,#(KKEY-4-OFFKEY)
cmn x2,#OFFKEY
ccmp x3,x5,#0,ge
cset x25,gt
ldr x11,[x28,#O_TNEG]
ldr x20,[x28,#O_TDIRP]
ldr x24,[x28,#O_EMPTY]
mov x16,x9
str x16,[x28,#O_TPOS]
str x25,[x28,#O_TSLOW]
cmp x11,x16
b.eq .Lp_allempty
add x19,x15,#S_BPL
strh wzr,[x19],#2
mov x4,x15
mov x5,#NFV
add x6,x15,x5
//@end
.macro BP_EXT r,lbl
\lbl:
rbit x7,\r
clz x7,x7
add x7,x8,x7,lsr #3
strh w7,[x19],#2
sub x9,\r,#1
ands \r,\r,x9
b.ne \lbl
.endm
//@seg bp_scan
.Lsc_w:
ldp x2,x3,[x4],#16
orr x7,x2,x3
cbz x7,.Lsc_n
stp xzr,xzr,[x4,#-16]
sub x8,x4,x15
sub x8,x8,#16
cbz x2,.Lsc_w2
BP_EXT x2,.Lsc_b1
.Lsc_w2:
cbz x3,.Lsc_n
add x8,x8,#8
BP_EXT x3,.Lsc_b2
.Lsc_n:
cmp x4,x6
b.lo .Lsc_w
//@end
//@seg pair_arr_init
str xzr,[x4]
mov x5,#NFV
strh w5,[x19]
add x19,x15,#S_BPL
ldr x22,[x28,#O_ARENA]
ldp x26,x27,[x28,#O_DA0]
mov x12,#KKEY
mov x21,#(KKEY*LASTADD)
mov x13,#(NMAXPOS-1)
cbz x25,.Lp_fast
//@end
//@seg pair_arr
.Lp_arr:
ldrh w0,[x19],#2
ldrh w1,[x19]
lsl x10,x0,#CW
mov x17,x11
bl pt_rows
add x2,x20,x0,lsl #3
sub x3,x1,x0
tbz x3,#0,.Lf_even
str x7,[x2],#8
.Lf_even:
lsr x3,x3,#1
cbz x3,.Lf_done
.Lf_loop:
stp x7,x7,[x2],#16
subs x3,x3,#1
b.ne .Lf_loop
.Lf_done:
cmp x1,#NFV
b.ne .Lp_arr
str x22,[x28,#O_ARENA]
ldr x30,[x28,#O_SPSAVE]
ret
//@end
//@seg pair_inc_init
.Lp_fast:
add x14,x15,#1024
add x30,x15,#4,lsl #12
add x10,x15,#12,lsl #12
add x29,x15,#60,lsl #12
mov x17,x11
lsl x11,x27,#3
sub x11,x11,x27
mov x9,x10
mov x0,x29
mov x13,#1
mov x19,#0
mov x25,#0
add x22,x22,#63
bic x22,x22,#63
mov x23,x22
mov x8,#NFV
.Lii_row:
ldp x1,x2,[x17],#16
ldp x4,x5,[x17],#16
ldr x6,[x17],#8
ubfx x3,x1,#CW,#NF
cbz x3,.Lii_hi
sub x3,x8,x3
ldrh w7,[x14,x3,lsl #1]
strh w13,[x14,x3,lsl #1]
orr x7,x7,x19,lsl #17
str w7,[x30,x13,lsl #2]
add x13,x13,#1
.Lii_hi:
ubfx x3,x2,#CW,#NF
cbz x3,.Lii_b0
sub x3,x8,x3
ldrh w7,[x14,x3,lsl #1]
strh w13,[x14,x3,lsl #1]
orr x7,x7,#0x10000
orr x7,x7,x19,lsl #17
str w7,[x30,x13,lsl #2]
add x13,x13,#1
.Lii_b0:
asr x1,x1,#32
asr x2,x2,#32
subs x7,x2,x1
strh w7,[x0],#2
madd x4,x1,x26,x4
madd x5,x1,x27,x5
madd x6,x7,x12,x6
add x6,x6,x1
tbnz x9,#5,.Lii_co
mov x3,#8
stp x6,x3,[x9]
str x4,[x9,#16]
stp x11,x5,[x9,#32]
add x9,x9,#32
b .Lii_ac
.Lii_co:
add x3,x6,x21,lsl #1
str x3,[x9,#-8]
stp x4,x5,[x9,#16]
add x9,x9,#32
.Lii_ac:
tbnz w7,#31,.Lii_inact
tbnz x22,#5,.Lii_ao
mov x3,#8
stp x6,x3,[x22]
str x4,[x22,#16]
stp x11,x5,[x22,#32]
add x22,x22,#32
b .Lii_nx
.Lii_ao:
add x3,x6,x21,lsl #1
str x3,[x22,#-8]
stp x4,x5,[x22,#16]
add x22,x22,#32
b .Lii_nx
.Lii_inact:
add x25,x25,#1
.Lii_nx:
add x19,x19,#1
cmp x17,x16
b.lo .Lii_row
str x19,[x28,#O_TMP]
tbz x9,#5,.Lii_ce
ldr x6,[x9,#-32]
add x6,x6,x21
str x6,[x9,#-32]
str xzr,[x9,#-8]
stp xzr,xzr,[x9,#16]
add x9,x9,#32
b .Lii_cd
.Lii_ce:
ldr x6,[x9,#-40]
sub x6,x6,x21
str x6,[x9,#-40]
.Lii_cd:
mov x16,x9
sub x12,x16,x10
lsr x12,x12,#6
sub x12,x12,#1
and x3,x12,#15
adr x11,.Li_cfin
sub x11,x11,x3,lsl #4
adr x4,.Li_cbig
cmp x12,#16
csel x11,x4,x11,hs
add x19,x15,#S_BPL
ldrh w0,[x19],#2
ldrh w1,[x19]
cmp x22,x23
b.eq .Lii_b0e
tbz x22,#5,.Lii_ae
ldr x6,[x22,#-32]
add x6,x6,x21
str x6,[x22,#-32]
str xzr,[x22,#-8]
stp xzr,xzr,[x22,#16]
add x22,x22,#32
mov x13,x23
b .Lf_fill
.Lii_ae:
ldr x6,[x22,#-40]
sub x6,x6,x21
str x6,[x22,#-40]
mov x13,x23
b .Lf_fill
.Lii_b0e:
mov x13,x24
b .Lf_fill
//@end
//@seg pair_inc_bp
.Li_bp:
ldrh w0,[x19],#2
ldrh w1,[x19]
ldrh w3,[x14,x0,lsl #1]
strh wzr,[x14,x0,lsl #1]
.Li_ev:
ldr w4,[x30,x3,lsl #2]
and x3,x4,#0xffff
lsr x6,x4,#17
ldrsh w7,[x29,x6,lsl #1]
bic x8,x6,#1
add x8,x10,x8,lsl #5
tbnz x6,#0,.Li_evo
tbnz w4,#16,.Li_ehie
ldr x4,[x8,#16]
add x4,x4,x26
str x4,[x8,#16]
ldr x5,[x8,#40]
add x5,x5,x27
str x5,[x8,#40]
ldr x4,[x8]
sub x4,x4,#(KKEY-1)
str x4,[x8]
sub w7,w7,#1
strh w7,[x29,x6,lsl #1]
cmn w7,#1
cinc x25,x25,eq
cbnz w3,.Li_ev
b .Li_evdone
.Li_ehie:
ldr x4,[x8]
add x4,x4,#KKEY
str x4,[x8]
adds w7,w7,#1
strh w7,[x29,x6,lsl #1]
sub x4,x25,#1
csel x25,x4,x25,eq
cbnz w3,.Li_ev
b .Li_evdone
.Li_evo:
tbnz w4,#16,.Li_ehio
ldp x4,x5,[x8,#48]
add x4,x4,x26
add x5,x5,x27
stp x4,x5,[x8,#48]
ldr x4,[x8,#24]
sub x4,x4,#(KKEY-1)
str x4,[x8,#24]
sub w7,w7,#1
strh w7,[x29,x6,lsl #1]
cmn w7,#1
cinc x25,x25,eq
cbnz w3,.Li_ev
b .Li_evdone
.Li_ehio:
ldr x4,[x8,#24]
add x4,x4,#KKEY
str x4,[x8,#24]
adds w7,w7,#1
strh w7,[x29,x6,lsl #1]
sub x4,x25,#1
csel x25,x4,x25,eq
cbnz w3,.Li_ev
.Li_evdone:
mov x13,x22
mov x17,x10
cbnz x25,.Li_filt
br x11
.Li_cbig:
lsr x23,x12,#4
.Li_c16:
.rept 16
ld64b x2,[x17]
add x17,x17,#64
st64b x2,[x22]
add x22,x22,#64
.endr
subs x23,x23,#1
b.ne .Li_c16
and x3,x12,#15
adr x4,.Li_cfin
sub x4,x4,x3,lsl #4
br x4
.rept 15
ld64b x2,[x17]
add x17,x17,#64
st64b x2,[x22]
add x22,x22,#64
.endr
.Li_cfin:
ld64b x2,[x17]
st64b x2,[x22]
add x22,x22,#64
.Lf_fill:
sub x3,x1,x0
lsr x4,x3,#4
cbz x4,.Lf_rem
.Lf_16:
.rept 8
stp x13,x13,[x20],#16
.endr
subs x4,x4,#1
b.ne .Lf_16
.Lf_rem:
ubfx x4,x3,#1,#3
adr x5,.Lf_r0
sub x5,x5,x4,lsl #2
br x5
.rept 7
stp x13,x13,[x20],#16
.endr
.Lf_r0:
tbz x3,#0,.Lf_dn
str x13,[x20],#8
.Lf_dn:
cmp x1,#NFV
b.ne .Li_bp
str x22,[x28,#O_ARENA]
ldr x30,[x28,#O_SPSAVE]
ret
.Li_filt:
mov x8,x10
ldr x6,[x28,#O_TMP]
tbz x6,#0,.Li_fune
ldr x4,[x16,#-64]
sub x4,x4,x21
str x4,[x16,#-64]
b .Li_fgo
.Li_fune:
ldr x4,[x16,#-40]
add x4,x4,x21
str x4,[x16,#-40]
.Li_fgo:
lsl x7,x27,#3
sub x7,x7,x27
mov x9,x29
mov x23,#0
.Li_fl:
ldrsh w2,[x9],#2
tbnz w2,#31,.Li_fsk
tbnz x23,#0,.Li_fro
ldr x4,[x8]
ldr x2,[x8,#16]
ldr x3,[x8,#40]
b .Li_fw
.Li_fro:
ldr x4,[x8,#24]
sub x4,x4,x21,lsl #1
ldp x2,x3,[x8,#48]
.Li_fw:
tbnz x22,#5,.Li_fwo
mov x5,#8
stp x4,x5,[x22]
str x2,[x22,#16]
stp x7,x3,[x22,#32]
add x22,x22,#32
b .Li_fsk
.Li_fwo:
add x4,x4,x21,lsl #1
str x4,[x22,#-8]
stp x2,x3,[x22,#16]
add x22,x22,#32
.Li_fsk:
tbnz x23,#0,.Li_fadv
add x23,x23,#1
cmp x23,x6
b.lo .Li_fl
b .Li_fdn
.Li_fadv:
add x8,x8,#64
add x23,x23,#1
cmp x23,x6
b.lo .Li_fl
.Li_fdn:
tbz x6,#0,.Li_free
ldr x4,[x16,#-64]
add x4,x4,x21
str x4,[x16,#-64]
b .Li_fck
.Li_free:
ldr x4,[x16,#-40]
sub x4,x4,x21
str x4,[x16,#-40]
.Li_fck:
cmp x22,x13
b.eq .Li_fe
tbz x22,#5,.Li_fae
ldr x4,[x22,#-32]
add x4,x4,x21
str x4,[x22,#-32]
str xzr,[x22,#-8]
stp xzr,xzr,[x22,#16]
add x22,x22,#32
b .Lf_fill
.Li_fae:
ldr x4,[x22,#-40]
sub x4,x4,x21
str x4,[x22,#-40]
b .Lf_fill
.Li_fe:
mov x13,x24
b .Lf_fill
//@end
//@seg pair_empty
.Lp_allempty:
mov x0,x24
mov x1,x24
mov x2,x24
mov x3,x24
mov x4,x24
mov x5,x24
mov x6,x24
mov x7,x24
mov x9,#(NFV/32)
.Lp_ae:
.rept 4
st64b x0,[x20]
add x20,x20,#64
.endr
subs x9,x9,#1
b.ne .Lp_ae
ldr x30,[x28,#O_SPSAVE]
ret
//@end
//@seg rows_fast
pt_rows:
add x22,x22,#63
bic x22,x22,#63
mov x23,x22
cbnz x25,.Lr_slow
lsl x14,x27,#3
sub x14,x14,x27
mov x15,#8
.Lr_row:
ldp x2,x3,[x17],#16
ldp x4,x5,[x17],#16
ldr x6,[x17],#8
add x2,x2,x10
add x3,x3,x10
asr x2,x2,#32
asr x3,x3,#32
subs x7,x3,x2
b.lt .Lr_next
madd x4,x2,x26,x4
madd x5,x2,x27,x5
madd x6,x7,x12,x6
add x6,x6,x2
tbnz x22,#5,.Lr_fodd
stp x6,x15,[x22]
str x4,[x22,#16]
stp x14,x5,[x22,#32]
add x22,x22,#32
b .Lr_next
.Lr_fodd:
add x6,x6,x21,lsl #1
str x6,[x22,#-8]
stp x4,x5,[x22,#16]
add x22,x22,#32
.Lr_next:
cmp x17,x16
b.lo .Lr_row
b .Lr_post
//@end
//@seg rows_slow
.Lr_slow:
.Ls_row:
ldp x2,x3,[x17],#16
ldp x4,x5,[x17],#16
ldr x6,[x17],#8
add x2,x2,x10
add x3,x3,x10
asr x2,x2,#32
asr x3,x3,#32
.Ls_piece:
subs x7,x3,x2
b.lt .Ls_next
cmp x7,x13
csel x7,x7,x13,ls
add x8,x2,#OFFKEY
cmp x8,#(KKEY-3)
csel x9,x2,xzr,ls
b.ls .Ls_key
mov x14,#3
sdiv x15,x2,x14
msub x9,x15,x14,x2
cmp x9,#0
add x15,x9,#3
csel x9,x15,x9,lt
.Ls_key:
madd x15,x7,x12,x6
add x15,x15,x9
madd x8,x2,x26,x4
madd x9,x2,x27,x5
tbnz x22,#5,.Ls_odd
mov x14,#8
stp x15,x14,[x22]
lsl x14,x27,#3
sub x14,x14,x27
str x8,[x22,#16]
stp x14,x9,[x22,#32]
add x22,x22,#32
b .Ls_adv
.Ls_odd:
add x15,x15,x21,lsl #1
str x15,[x22,#-8]
stp x8,x9,[x22,#16]
add x22,x22,#32
.Ls_adv:
add x2,x2,x7
add x2,x2,#1
b .Ls_piece
.Ls_next:
cmp x17,x16
b.lo .Ls_row
//@end
//@seg rows_post
.Lr_post:
cmp x22,x23
b.eq .Lr_none
tbz x22,#5,.Lr_peven
ldr x6,[x22,#-32]
add x6,x6,x21
str x6,[x22,#-32]
str xzr,[x22,#-8]
stp xzr,xzr,[x22,#16]
add x22,x22,#32
mov x7,x23
ret
.Lr_peven:
ldr x6,[x22,#-40]
sub x6,x6,x21
str x6,[x22,#-40]
mov x7,x23
ret
.Lr_none:
mov x7,x24
ret
//@end
//@seg e3_cell
pt_e3_cell:
ldp x2,x3,[x28,#O_K2]
ldr x15,[x28,#O_SCR]
add x15,x15,#(S_E3S>>12),lsl #12
mov x27,#1
lsl x27,x27,#32
mov x26,#1
lsl x26,x26,#38
lsl x4,x0,#CW3
add x5,x0,#1
lsl x5,x5,#CW3
sub x5,x5,#1
mvn x9,xzr
mov x17,#0xffff
add x1,x15,#4,lsl #12
add x19,x15,#3,lsl #12
mov x6,x4
add x7,x15,#1024
add x10,x15,#56
add x11,x19,#512
add x20,x1,#256
//@end
.macro E3C_BODY d8,d2,op4,done,top,cc
subs x8,x6,x2
csel x8,x8,xzr,hi
lsr x8,x8,#13
mul x8,x8,x8
umulh x8,x8,x3
cmp x8,x26
b.hi \done
str x8,[x7],#\d8
lsr x12,x8,#EB
strh w12,[x20],#\d2
lsr x13,x12,#2
lsl x13,x13,#NF
add x14,x13,#(1<<NF)
and x12,x12,#3
cmp x12,#0
csel x16,x13,x14,eq
str w16,[x11]
cmp x12,#1
csel x16,x13,x14,ls
str w16,[x11,#1024]
cmp x12,#2
csel x16,x13,x14,ls
str w16,[x11,#2048]
str w13,[x11,#3072]
\op4 x11,x11,#4
add x6,x6,x27
cmp x7,x10
b.\cc \top
\done:
str x9,[x7]
strh w17,[x20]
.endm
//@seg e3_cell_neg
.Le3_neg:
E3C_BODY -8,-2,sub,.Le3_nd,.Le3_neg,hi
//@end
//@seg e3_cell_mid
sub x6,x27,x5
add x7,x15,#1032
add x10,x15,#1992
add x11,x19,#516
add x20,x1,#258
//@end
//@seg e3_cell_pos
.Le3_pos:
E3C_BODY 8,2,add,.Le3_pd,.Le3_pos,lo
//@end
//@seg e3_cell_end
sub x8,x27,x5
cmp x4,x8
cset x0,hi
ret
//@end
//@seg e3_build_cell
pt_e3_build:
sub sp,sp,#48
str x30,[sp]
ldr x0,[x28,#O_CELL0]
str x0,[sp,#8]
.Le3_c:
bl pt_e3_cell
ldr x15,[x28,#O_SCR]
add x15,x15,#(S_E3S>>12),lsl #12
add x16,x15,#4,lsl #12
add x1,x16,#256
add x1,x1,x0,lsl #1
sub x4,x1,#2
mov x5,x1
ldr x6,[sp,#8]
ldr x7,[x28,#O_E3]
lsl x8,x6,#E3CELLSH
add x7,x7,x8,lsl #3
ldr x22,[x28,#O_ARENA]
ldr x24,[x28,#O_EMPTY3]
mov x9,#0
mov x17,#0
mov x19,#0
mov w20,#0x80000000
mov x26,#1
lsl x26,x26,#38
//@end
//@seg e3_build_bin
.Le3_b:
cmp x9,x17
b.hs .Le3_grow
.Le3_emit:
cbz x19,.Le3_empty
str x10,[x22]
str x22,[x7],#8
add x22,x22,#8
and x3,x9,#3
add x12,x21,x3,lsl #10
bic x2,x9,#3
lsl x2,x2,#(NF-2)
orr x25,x2,x2,lsl #32
cbz x23,.Le3_w4t
add x13,x12,x23
//@end
.macro E3_SUB4
ldp x2,x11,[x12],#16
sub x2,x25,x2
sub x11,x25,x11
stp x2,x11,[x22],#16
.endm
//@seg e3_build_cand
.Le3_w8:
E3_SUB4
E3_SUB4
cmp x12,x13
b.lo .Le3_w8
.Le3_w4t:
tbz x19,#2,.Le3_w2
E3_SUB4
.Le3_w2:
tbz x19,#1,.Le3_w1
ldr x2,[x12],#8
sub x2,x25,x2
str x2,[x22],#8
.Le3_w1:
tbz x19,#0,.Le3_wev
ldr w2,[x12],#4
sub w2,w25,w2
str w2,[x22],#4
str w20,[x22],#4
b .Le3_nx
.Le3_wev:
str x20,[x22],#8
//@end
//@seg e3_build_next
.Le3_nx:
add x9,x9,#1
cmp x9,#E3BMAX
b.ls .Le3_b
str x22,[x28,#O_ARENA]
ldr x0,[sp,#8]
add x0,x0,#1
str x0,[sp,#8]
ldr x1,[x28,#O_CELL1]
cmp x0,x1
b.lo .Le3_c
ldr x30,[sp]
add sp,sp,#48
ret
//@end
//@seg e3_build_empty
.Le3_empty:
str x24,[x7],#8
b .Le3_nx
//@end
.macro E3_ADV lu,ld,le,rn
\lu:
ldrh w11,[x5]
cmp x11,x9
b.hi \ld
add x5,x5,#2
b \lu
\ld:
ldrh w\rn,[x4]
cmp x\rn,x9
b.hi \le
sub x4,x4,#2
b \ld
\le:
.endm
//@seg e3_build_grow
.Le3_grow:
cmp x9,#E3BMAX
b.eq .Le3_last
E3_ADV .Le3_up,.Le3_dn,.Le3_gd,12
cmp x11,x12
csel x17,x11,x12,lo
mov x13,#E3BMAX
cmp x17,x13
csel x17,x17,x13,lo
add x12,x4,#2
sub x13,x5,#2
cmp x12,x13
b.hi .Le3_gz
sub x12,x12,x16
lsr x12,x12,#1
sub x13,x13,x16
lsr x13,x13,#1
sub x19,x13,x12
add x19,x19,#1
sub x10,x12,#128
add x21,x15,#3,lsl #12
add x21,x21,x12,lsl #2
bic x23,x19,#7
lsl x23,x23,#2
b .Le3_emit
.Le3_gz:
mov x19,#0
b .Le3_empty
//@end
//@seg e3_build_last
.Le3_last:
E3_ADV .Le3_lup,.Le3_ldn,.Le3_lem,11
add x12,x4,#2
sub x13,x5,#2
cmp x12,x13
b.hi .Le3_empty
mov x14,x22
sub x12,x12,x16
lsr x12,x12,#1
sub x13,x13,x16
lsr x13,x13,#1
sub x2,x12,#128
str x2,[x22],#8
add x12,x15,x12,lsl #3
add x13,x15,x13,lsl #3
mov x25,#PBMAX
.Le3_lw:
ldr x2,[x12],#8
sub x2,x26,x2
lsr x2,x2,#PB
cmp x2,x25
csel x2,x2,x25,ls
lsl x2,x2,#NF
str w2,[x22],#4
cmp x12,x13
b.ls .Le3_lw
str w20,[x22],#4
add x22,x22,#7
and x22,x22,#-8
str x14,[x7],#8
b .Le3_nx
//@end
//@seg ladd
pt_ladd:
mov x2,#0x9249
add x0,x0,x1
add x3,x0,x2
lsr x3,x3,#2
and x3,x3,x2
add x3,x3,x3,lsl #1
sub x0,x0,x3
ret
//@end
//@seg wheel_static
pt_wheel_static:
ldp x10,x11,[x0,#G_LANE]
ldr x12,[x0,#G_BAD]
mov x3,#3
mov x9,#0
.Lws_s:
mov x4,x9
mov x8,#0
mov x7,#0
.Lws_d:
udiv x5,x4,x3
msub x6,x5,x3,x4
lsl x6,x6,x7
orr x8,x8,x6
mov x4,x5
add x7,x7,#3
cmp x7,#18
b.lo .Lws_d
str w8,[x10,x9,lsl #2]
strh w9,[x11,x8,lsl #1]
lsr x5,x8,#9
orr x5,x8,x5
and x6,x5,#7
ubfx x7,x5,#3,#3
ubfx x4,x5,#6,#3
cmp x6,#0
ccmp x7,#0,#4,ne
ccmp x4,#0,#4,ne
cset x5,eq
strb w5,[x12,x9]
add x9,x9,#1
cmp x9,#729
b.lo .Lws_s
ret
//@end
//@seg bms_build
pt_bms_build:
str x30,[x28,#O_SPSAVE]
ldr x4,[x28,#O_GLB]
ldp x10,x11,[x4,#G_LANE]
ldr x12,[x4,#G_BAD]
ldr x5,[x28,#O_AE0]
ldr w6,[x10,x5,lsl #2]
mov x0,x6
mov x1,x6
bl pt_ladd
mov x7,x0
ldr x13,[x28,#O_SCR]
add x13,x13,#(S_BMS>>12),lsl #12
mov x9,#0
.Lb_s:
ldr w14,[x10,x9,lsl #2]
ldrb w15,[x12,x9]
mov x0,x14
mov x1,x6
bl pt_ladd
ldrh w0,[x11,x0,lsl #1]
ldrb w0,[x12,x0]
orr x15,x15,x0,lsl #1
mov x0,x14
mov x1,x7
bl pt_ladd
ldrh w0,[x11,x0,lsl #1]
ldrb w0,[x12,x0]
orr x15,x15,x0,lsl #2
strb w15,[x13,x9]
add x9,x9,#1
cmp x9,#729
b.lo .Lb_s
ldr x30,[x28,#O_SPSAVE]
ret
//@end
//@seg rec_build
pt_rec_build:
str x30,[x28,#O_SPSAVE]
ldr x4,[x28,#O_GLB]
ldp x10,x11,[x4,#G_LANE]
ldr x5,[x28,#O_AE1]
ldr w6,[x10,x5,lsl #2]
mov x0,x6
mov x1,x6
bl pt_ladd
mov x7,x0
ldr x5,[x28,#O_AE2]
ldr w8,[x10,x5,lsl #2]
ldr x13,[x28,#O_SCR]
add x13,x13,#(S_BMS>>12),lsl #12
ldr x14,[x28,#O_REC]
ldr x2,[x28,#O_FLAV]
add x3,x4,#G_TB8
ldr x15,[x3,x2,lsl #3]
movz x19,#(REGBYTES & 0xffff)
movk x19,#(REGBYTES >> 16),lsl #16
mov x9,#0
mov x20,x14
.Lr_u:
ldr w21,[x10,x9,lsl #2]
mov x0,x21
mov x1,x8
bl pt_ladd
ldrh w0,[x11,x0,lsl #1]
add x2,x0,x0,lsl #2
add x2,x14,x2,lsl #4
str x2,[x20]
ldrb w22,[x13,x9]
mov x0,x21
mov x1,x6
bl pt_ladd
ldrh w0,[x11,x0,lsl #1]
ldrb w23,[x13,x0]
mov x0,x21
mov x1,x7
bl pt_ladd
ldrh w0,[x11,x0,lsl #1]
ldrb w24,[x13,x0]
lsl x2,x22,#6
add x2,x2,x23,lsl #3
add x2,x2,x24
madd x3,x2,x19,x15
str x3,[x20,#8]
add x3,x3,#8
str x3,[x20,#16]
add x3,x3,#8
str x3,[x20,#24]
lsl x2,x23,#6
add x2,x2,x24,lsl #3
add x2,x2,x22
madd x3,x2,x19,x15
str x3,[x20,#32]
add x3,x3,#8
str x3,[x20,#40]
add x3,x3,#8
str x3,[x20,#48]
lsl x2,x24,#6
add x2,x2,x22,lsl #3
add x2,x2,x23
madd x3,x2,x19,x15
str x3,[x20,#56]
add x3,x3,#8
str x3,[x20,#64]
add x3,x3,#8
str x3,[x20,#72]
add x20,x20,#80
add x9,x9,#1
cmp x9,#729
b.lo .Lr_u
ldr x30,[x28,#O_SPSAVE]
ret
//@end
//@seg p2_build
pt_p2_build:
str x30,[x28,#O_SPSAVE]
ldr x4,[x28,#O_GLB]
ldp x10,x11,[x4,#G_LANE]
ldr x5,[x28,#O_AE2]
ldr w8,[x10,x5,lsl #2]
mov x0,x8
mov x1,x8
bl pt_ladd
mov x9,x0
ldr x14,[x28,#O_REC]
ldr x15,[x28,#O_P2]
mov x7,#0
mov x6,#0
.Lp2_c:
mov x5,#0
.Lp2_u:
ldr w21,[x10,x5,lsl #2]
mov x0,x21
mov x1,x7
bl pt_ladd
ldrh w0,[x11,x0,lsl #1]
add x2,x0,x0,lsl #2
add x2,x14,x2,lsl #4
str x2,[x15],#8
add x5,x5,#1
cmp x5,#729
b.lo .Lp2_u
add x6,x6,#1
cmp x6,#1
csel x7,x8,x9,eq
cmp x6,#3
b.lo .Lp2_c
ldr x30,[x28,#O_SPSAVE]
ret
//@end
//@seg m3x_build
pt_m3x_build:
ldr x0,[x0,#G_M3X]
sub x1,x0,#((2*M3XR)>>12),lsl #12
add x2,x0,#((2*M3XR)>>12),lsl #12
mov x5,#(M3XR0*729)
.Lm3_l:
strh w5,[x1],#2
add x5,x5,#729
cmp x5,#2187
csel x5,xzr,x5,eq
cmp x1,x2
b.lo .Lm3_l
ret
//@end
//@seg mb_blocks
pt_mb_build:
ldr x4,[x0,#G_MB]
ldr x1,[x0,#G_SCR]
movz x5,#((2*(4096*MBT0+2048)) & 0xffff)
movk x5,#((2*(4096*MBT0+2048)) >> 16),lsl #16
sub x0,x4,x5
mov x2,x1
mov x3,#0
.Lmb_blk:
mov x6,#(8+24*MBR0)
lsl x7,x3,#3
add x6,x6,x7
add x9,x7,#80
mov x5,#0
.Lmb_k:
strh w6,[x2],#2
add x6,x6,#24
sub x8,x6,#72
cmp x6,x9
csel x6,x8,x6,hs
add x5,x5,#1
cmp x5,#4096
b.lo .Lmb_k
add x3,x3,#1
cmp x3,#3
b.lo .Lmb_blk
//@end
//@seg mb_copy
mov x10,#(2*MBT0)
mov x3,#MBTM0
add x11,x1,#8192
add x12,x11,#8192
.Lmb_t:
cmp x3,#0
csel x13,x1,x11,eq
cmp x3,#2
csel x13,x12,x13,eq
add x14,x0,#8192
.Lmb_c:
.rept 8
ldp x15,x16,[x13],#16
stp x15,x16,[x0],#16
.endr
cmp x0,x14
b.lo .Lmb_c
add x3,x3,#1
cmp x3,#3
csel x3,xzr,x3,eq
subs x10,x10,#1
b.ne .Lmb_t
ret
//@end
//@seg tb_chb3
pt_tb_chb3:
adr x12,famof_tab
mov x17,#255
mov x5,#0
.Lc3_m:
ldrb w7,[x12,x5]
eor x8,x5,#7
mov x6,#0
.Lc3_l:
ldrsw x9,[x3,x6,lsl #2]
add x9,x2,x9
mov x10,#7
madd x10,x6,x10,x7
mov x11,#(NMAXPOS*4)
madd x10,x10,x11,x1
mov x13,#0
mov x14,#0
mov x15,#0
.Lc3_s:
lsr x16,x8,x14
and x16,x16,#1
add x13,x13,x16
add x14,x14,#1
cmp x14,#3
csel x14,xzr,x14,eq
cmp x13,#0
ccmp x7,x17,#4,ne
b.eq .Lc3_null
sub x16,x13,#1
ldrsw x16,[x10,x16,lsl #2]
add x16,x2,x16
str x16,[x0],#8
b .Lc3_n
.Lc3_null:
str x9,[x0],#8
.Lc3_n:
add x15,x15,#1
cmp x15,#NMAXPOS
b.lo .Lc3_s
str x9,[x0],#8
add x6,x6,#1
cmp x6,#3
b.lo .Lc3_l
add x5,x5,#1
cmp x5,#8
b.lo .Lc3_m
ret
//@end
//@seg tb_fb
pt_tb_fb:
mov x5,#0
mov x20,#(3*SLOTN*8)
.Lfb_b:
lsr x6,x5,#1
orr x6,x6,x5,lsl #2
and x6,x6,#7
lsr x7,x5,#2
orr x7,x7,x5,lsl #1
and x7,x7,#7
madd x8,x5,x20,x1
madd x9,x6,x20,x1
madd x10,x7,x20,x1
mov x11,#(3*SLOTN)
.Lfb_i:
ldr x12,[x8],#8
ldr x13,[x9],#8
ldr x14,[x10],#8
mov x15,#(KKEY/6)
.Lfb_k:
stp x12,x13,[x0],#16
stp x14,x12,[x0],#16
stp x13,x14,[x0],#16
subs x15,x15,#1
b.ne .Lfb_k
subs x11,x11,#1
b.ne .Lfb_i
add x5,x5,#1
cmp x5,#8
b.lo .Lfb_b
ret
//@end
//@seg tb_regions
pt_tb_regions:
movz x20,#((SPANK*8) & 0xffff)
movk x20,#((SPANK*8) >> 16),lsl #16
mov x5,#0
.Lrg_r:
lsr x6,x5,#6
ubfx x7,x5,#3,#3
and x8,x5,#7
mov x9,#0
.Lrg_b:
cmp x9,#0
csel x10,x6,x7,eq
cmp x9,#2
csel x10,x8,x10,eq
madd x11,x10,x20,x1
add x12,x0,x20
.Lrg_c:
.rept 4
ldp x13,x14,[x11],#16
stp x13,x14,[x0],#16
.endr
cmp x0,x12
b.lo .Lrg_c
add x9,x9,#1
cmp x9,#3
b.lo .Lrg_b
add x5,x5,#1
cmp x5,#512
b.lo .Lrg_r
ret
//@end
//@seg tb_driver
pt_tb_build:
sub sp,sp,#48
str x30,[sp]
stp x0,x1,[sp,#8]
ldr x2,[x0,#G_SCR]
str x2,[sp,#24]
adr x3,ct_base
mov x4,#(21*NMAXPOS*4)
madd x1,x1,x4,x3
movz x4,#(42*NMAXPOS*4)
add x4,x3,x4
mov x0,x2
mov x2,x3
mov x3,x4
bl pt_tb_chb3
ldr x2,[sp,#24]
add x0,x2,#16,lsl #12
mov x1,x2
bl pt_tb_fb
ldp x3,x4,[sp,#8]
add x3,x3,#G_TB8
ldr x0,[x3,x4,lsl #3]
ldr x2,[sp,#24]
add x1,x2,#16,lsl #12
bl pt_tb_regions
ldr x30,[sp]
add sp,sp,#48
ret
//@end
//@seg global_init
pt_global_init:
sub sp,sp,#32
str x30,[sp]
str x0,[sp,#8]
bl pt_wheel_static
ldr x0,[sp,#8]
bl pt_m3x_build
ldr x0,[sp,#8]
bl pt_mb_build
ldr x0,[sp,#8]
mov x1,#0
bl pt_tb_build
ldr x0,[sp,#8]
mov x1,#1
bl pt_tb_build
ldr x30,[sp]
add sp,sp,#32
ret
//@end
//@seg orbit_check
pt_orbit_check:
ldr x1,[x28,#O_K1]
mov x2,#CHK_K1
cmp x1,x2
mov x0,#1
b.hi .Lck_ret
mov x2,#1
lsl x2,x2,#39
ldr x1,[x28,#O_EK1]
cmp x1,x2
mov x0,#3
b.lo .Lck_ret
ldr x1,[x28,#O_EK2]
cmp x1,x2
mov x0,#5
b.lo .Lck_ret
ldr x1,[x28,#O_GW0]
mov x0,#4
tbnz x1,#63,.Lck_ret
mov x0,#0
.Lck_ret:
ret
//@end
//@seg empty_init
pt_empty_init:
ldr x8,[x28,#O_EMPTY]
ldr x3,[x28,#O_DB0]
lsl x4,x3,#3
sub x4,x4,x3
mov x0,#(KKEY*(NULLSLOT+LASTADD))
mov x1,#8
mov x2,#0
mov x3,#0
mov x5,#0
mov x6,#0
mov x7,#0
st64b x0,[x8]
ldr x2,[x28,#O_EMPTY3]
str xzr,[x2]
mov w3,#0x80000000
str w3,[x2,#8]
ldr x2,[x28,#O_SENT]
str w3,[x2]
ldr x2,[x28,#O_SCR]
mov x3,#(S_BPL/16)
.Lei_z:
stp xzr,xzr,[x2],#16
subs x3,x3,#1
b.ne .Lei_z
ret
//@end
//@seg build_dir
pt_build_dir:
sub sp,sp,#32
str x30,[sp]
ldr x2,[x28,#O_BIN0]
str x2,[sp,#8]
.Ld_bin:
mov x3,#0
str x3,[sp,#16]
.Ld_f1:
ldr x0,[sp,#8]
ldr x1,[sp,#16]
bl pt_pair
ldr x3,[sp,#16]
add x3,x3,#1
str x3,[sp,#16]
cmp x3,#NFV
b.lo .Ld_f1
ldr x2,[sp,#8]
add x2,x2,#1
str x2,[sp,#8]
ldr x4,[x28,#O_BIN1]
cmp x2,x4
b.lo .Ld_bin
ldr x30,[sp]
add sp,sp,#32
ret
//@end
//@seg orbit_build
pt_orbit_build:
sub sp,sp,#32
str x30,[sp]
bl pt_orbit_check
cbnz x0,.Lob_fail
bl pt_empty_init
bl pt_bms_build
bl pt_rec_build
bl pt_p2_build
bl pt_e3_build
bl pt_build_dir
mov x0,#0
.Lob_fail:
ldr x30,[sp]
add sp,sp,#32
ret
//@end
//@seg frame_init
pt_frame_init:
ldp x2,x3,[x28,#O_DA0]
add x12,x2,x2,lsl #1
add x11,x3,x3
add x13,x11,x3
add x15,x11,x11
add x17,x15,x3
add x16,x13,x13
add x4,x16,x3
add x14,x16,x13
ldr x5,[x28,#O_GLB]
ldp x2,x10,[x5,#G_M3X]
str x2,[sp,#FR_M3X]
add x5,sp,#FR_MB
st64b x10,[x5]
ldp x0,x2,[x28,#O_MU21]
ldr x1,[x28,#O_DIR]
ldp x3,x5,[x28,#O_DA1]
mov x4,x10
ldp x6,x7,[x28,#O_DA2]
add x9,sp,#FR_MU
st64b x0,[x9]
ldr x2,[x28,#O_E3]
str x2,[sp,#FR_E3]
ldr x2,[x28,#O_P2]
str x2,[sp,#FR_P2]
ldr x2,[x28,#O_PTR0]
str x2,[sp,#FR_PTR0]
ldr x2,[x28,#O_PTRS]
str x2,[sp,#FR_PTRS]
ldr x3,[x28,#O_LUT]
stp x3,x2,[sp,#FR_L3PIN]
strh wzr,[sp,#FR_U3]
//@end
//@seg pin_regs
pt_pin:
ldr x16,[x28,#O_LUT]
ldr x17,[x28,#O_PTRS]
ldp x26,x27,[x28,#O_DA0]
ldr x29,[x28,#O_MU10]
ldr x28,[x28,#O_DIR]
ret
//@end
//@seg entry_go
.Lent_go:
ldp x24,x25,[x28,#O_A0]
ldr x4,[x28,#O_REC]
ldr x9,[x4,#8]
ldr x8,[x28,#O_SENT]
bl pt_pin
stp x16,x17,[sp,#FR_L3PIN]
add sp,sp,#FR_MU
sub x0,sp,#(FR_MU-FR_MB)
ld64b x10,[x0]
b .Lp_row
//@end
//@seg entry_m1
pt_entry_m1:
mov x28,x0
mov x0,#PBMAX
mov x1,#0
bl pt_pair
ldr x15,[x28,#O_SCR]
mov x3,#S_X
add x17,x15,x3
ldr x16,[x28,#O_TPOS]
ldr x25,[x28,#O_TSLOW]
mov x10,#0
ldr x22,[x28,#O_ARENA]
ldp x26,x27,[x28,#O_DA0]
mov x12,#KKEY
mov x21,#(KKEY*LASTADD)
mov x13,#(NMAXPOS-1)
ldr x24,[x28,#O_EMPTY]
cmp x17,x16
mov x7,x24
b.eq .Le1_skip
bl pt_rows
.Le1_skip:
str x22,[x28,#O_ARENA]
mov x19,x7
b .Lent_go
//@end
//@seg entry_m0
pt_entry_m0:
mov x28,x0
mov x0,#PBMAX
mov x1,#0
bl pt_pair
ldr x15,[x28,#O_SCR]
mov x3,#S_X
add x16,x15,x3
sub x17,x16,#40
ldr x2,[x28,#O_TNEG]
ldr x25,[x28,#O_TSLOW]
mov x10,#0
ldr x22,[x28,#O_ARENA]
ldp x26,x27,[x28,#O_DA0]
mov x12,#KKEY
mov x21,#(KKEY*LASTADD)
mov x13,#(NMAXPOS-1)
ldr x24,[x28,#O_EMPTY]
mov x4,#1
lsl x4,x4,#32
cmp x2,x16
mov x7,x24
b.eq .Le0_skip
str x4,[x17]
bl pt_rows
.Le0_skip:
str x22,[x28,#O_ARENA]
mov x19,x7
b .Lent_go
//@end
//@seg entry_m2
pt_entry_m2:
mov x28,x0
ldr x13,[x28,#O_E3]
mov x10,#E3BMAX
ldr x8,[x13,x10,lsl #3]
ldr x5,[x8],#8
mov x3,#1
subs x3,x3,x5
mov x6,#1
csel x5,x5,x6,le
b.le .Lm2_go
.Lm2_skip:
ldr w6,[x8]
tbnz w6,#31,.Lm2_go
add x8,x8,#4
subs x3,x3,#1
b.ne .Lm2_skip
.Lm2_go:
ldp x20,x23,[x28,#O_A0]
mov x7,#0
mov x4,#0
bl pt_pin
strh wzr,[sp,#FR_U3]
b pt_handoff3c
//@end
ct_base:
CHAFL 8,0
CHAFL 8,1
CHAFL 8,2
CHAFL 9,0
CHAFL 9,1
CHAFL 9,2
cha_null:
.long .Lp_null0 - ct_base
.long .Lp_null1 - ct_base
.long .Lp_null2 - ct_base
famof_tab:
.byte 0,4,2,6,1,5,3,255
.balign 4
CHAINS 8,0
CHAINS 8,1
CHAINS 8,2
CHAINS 9,0
CHAINS 9,1
CHAINS 9,2
.noaltmacro
//@ntt55_start
.text
.balign 4
.macro H4B a,b,c,d
subs x15,\a,x20
csel \a,x15,\a,hs
umulh x15,\b,x10
mul \b,\b,x9
msub \b,x15,x19,\b
umulh x15,\c,x12
mul \c,\c,x11
msub \c,x15,x19,\c
umulh x15,\d,x14
mul \d,\d,x13
msub \d,x15,x19,\d
add x27,\a,\c
subs x15,x27,x20
csel x27,x15,x27,hs
subs x28,\a,\c
add x15,x28,x20
csel x28,x28,x15,hs
add x29,\b,\d
subs x15,x29,x20
csel x29,x15,x29,hs
add x21,\b,x20
sub x21,x21,\d
umulh x15,x21,x23
mul x21,x21,x22
msub x21,x15,x19,x21
add \a,x27,x29
add \c,x27,x20
sub \c,\c,x29
add \b,x28,x21
add \d,x28,x20
sub \d,\d,x21
.endm
.macro H1B a,b,c,d
umulh x15,\b,x10
mul \b,\b,x9
msub \b,x15,x19,\b
subs x15,\b,x19
csel \b,x15,\b,hs
umulh x15,\c,x12
mul \c,\c,x11
msub \c,x15,x19,\c
subs x15,\c,x19
csel \c,x15,\c,hs
umulh x15,\d,x14
mul \d,\d,x13
msub \d,x15,x19,\d
subs x15,\d,x19
csel \d,x15,\d,hs
add x27,\a,\c
subs x15,x27,x19
csel x27,x15,x27,hs
subs x28,\a,\c
add x15,x28,x19
csel x28,x28,x15,hs
add x29,\b,\d
subs x15,x29,x19
csel x29,x15,x29,hs
add x21,\b,x19
sub x21,x21,\d
umulh x15,x21,x23
mul x21,x21,x22
msub x21,x15,x19,x21
subs x15,x21,x19
csel x21,x15,x21,hs
add \a,x27,x29
subs x15,\a,x19
csel \a,x15,\a,hs
subs \c,x27,x29
add x15,\c,x19
csel \c,\c,x15,hs
add \b,x28,x21
subs x15,\b,x19
csel \b,x15,\b,hs
subs \d,x28,x21
add x15,\d,x19
csel \d,\d,x15,hs
.endm
.macro PWMU a,b,o
subs x5,\a,x20
csel \a,x5,\a,hs
subs x5,\a,x19
csel \a,x5,\a,hs
subs x5,\b,x20
csel \b,x5,\b,hs
subs x5,\b,x19
csel \b,x5,\b,hs
mul x5,\a,\b
umulh \o,\a,\b
mul x7,x5,x21
umulh x8,x7,x19
cmp x5,#1
adc \o,\o,x8
subs x7,\o,x19
csel \o,x7,\o,hs
.endm
.macro G3_HEAD
ldr x4,[x0],#8
ldr x5,[x1],#8
ldr x6,[x2],#8
ldp x15,x16,[x14]
umulh x7,x4,x16
mul x4,x4,x15
msub x4,x7,x19,x4
subs x8,x4,x19
csel x4,x8,x4,hs
ldp x15,x16,[x14,#16]
umulh x7,x5,x16
mul x5,x5,x15
msub x5,x7,x20,x5
subs x8,x5,x20
csel x5,x8,x5,hs
ldp x15,x16,[x14,#32]
umulh x7,x6,x16
mul x6,x6,x15
msub x6,x7,x21,x6
subs x8,x6,x21
csel x6,x8,x6,hs
subs x8,x4,x20
csel x7,x8,x4,hs
subs x5,x5,x7
add x8,x5,x20
csel x5,x5,x8,hs
umulh x7,x5,x23
mul x5,x5,x22
msub x5,x7,x20,x5
subs x8,x5,x20
csel x5,x8,x5,hs
.endm
.macro G3_SUBM inv_lo,inv_hi
subs x6,x6,x7
add x8,x6,x21
csel x6,x6,x8,hs
umulh x7,x6,\inv_hi
mul x6,x6,\inv_lo
msub x6,x7,x21,x6
subs x8,x6,x21
csel x6,x8,x6,hs
.endm
.macro G3_TAIL lbl
mul x9,x5,x19
umulh x10,x5,x19
adds x9,x9,x4
adc x10,x10,xzr
ldp x15,x16,[x14,#48]
mul x7,x6,x15
umulh x8,x6,x15
adds x9,x9,x7
adcs x10,x10,x8
adc x11,xzr,xzr
mul x7,x6,x16
umulh x8,x6,x16
adds x10,x10,x7
adc x11,x11,x8
adds x9,x9,x12
adcs x12,x10,x13
adc x13,x11,xzr
str x9,[x3],#8
cmp x0,x17
b.lo \lbl
.endm
.macro M4_RED
mul x5,x12,x3
ldp x6,x7,[x2]
mul x0,x6,x5
umulh x17,x6,x5
adds xzr,x12,x0
mul x0,x7,x5
umulh x6,x7,x5
adcs x12,x13,x0
ldp x7,x0,[x2,#16]
mul x13,x7,x5
adcs x13,x14,x13
umulh x7,x7,x5
mul x14,x0,x5
adcs x14,x15,x14
umulh x0,x0,x5
adc x15,x16,x0
adds x12,x12,x17
adcs x13,x13,x6
adcs x14,x14,x7
adc x15,x15,xzr
.endm
.macro M4_R off
ldr x5,[x1,\off]
mul x6,x8,x5
umulh x7,x8,x5
adds x12,x12,x6
mul x6,x9,x5
umulh x0,x9,x5
adcs x13,x13,x6
mul x6,x10,x5
umulh x17,x10,x5
adcs x14,x14,x6
mul x6,x11,x5
adcs x15,x15,x6
umulh x16,x11,x5
adc x16,x16,xzr
adds x13,x13,x7
adcs x14,x14,x0
adcs x15,x15,x17
adc x16,x16,xzr
M4_RED
.endm
.macro DB_F4 r,l
.\l\()4:
subs x15,x15,#4
b.lt .\l\()t
strb \r,[x5],#1
strb \r,[x5],#1
strb \r,[x5],#1
strb \r,[x5],#1
b .\l\()4
.\l\()t:
tbz x15,#1,.\l\()2
strb \r,[x5],#1
strb \r,[x5],#1
.\l\()2:
tbz x15,#0,.\l\()e
strb \r,[x5],#1
.\l\()e:
.endm
.macro DK_SH src,dst,cnt,lbl
mov x10,#0
mov x11,#0
\lbl:
ldr x12,[\src,x10,lsl #3]
lsl x13,x12,x8
orr x13,x13,x11
str x13,[\dst,x10,lsl #3]
lsr x11,x12,x9
add x10,x10,#1
cmp x10,\cnt
b.lo \lbl
.endm
.macro DK_INV inp,out,lok,lfix
udiv \out,\inp,x11
cmp \out,x12
csel \out,x12,\out,hi
lsr x14,\inp,#32
orr x15,x12,\inp,lsl #32
mul x16,\out,x19
umulh x17,\out,x19
subs x15,x15,x16
sbcs x14,x14,x17
b.ge \lok
\lfix:
sub \out,\out,#1
adds x15,x15,x19
adcs x14,x14,xzr
b.lt \lfix
\lok:
.endm
.macro DK_QRNND l1,l2
mul x14,x10,x20
umulh x15,x10,x20
adds x14,x14,x11
adc x12,x15,x10
add x12,x12,#1
msub x13,x12,x19,x11
cmp x13,x14
b.ls \l1
sub x12,x12,#1
add x13,x13,x19
\l1:
cmp x13,x19
b.lo \l2
add x12,x12,#1
sub x13,x13,x19
\l2:
.endm
.macro U1_M3 a0,a1,a2,m,r0,r1,r2,r3
mul \r0,\a0,\m
umulh \r1,\a0,\m
mul x19,\a1,\m
umulh \r2,\a1,\m
adds \r1,\r1,x19
mul x19,\a2,\m
umulh \r3,\a2,\m
adcs \r2,\r2,x19
adc \r3,\r3,xzr
asr x19,\a2,#63
and x19,x19,\m
sub \r3,\r3,x19
.endm
.macro U1_SH_DIV dst,lbl
cbz x7,\lbl
lsr x14,x14,x7
lsl x19,x15,x25
orr x14,x14,x19
lsr x15,x15,x7
lsl x19,x16,x25
orr x15,x15,x19
lsr x16,x16,x7
lsl x19,x17,x25
orr x16,x16,x19
\lbl:
mul x20,x14,x6
umulh x19,x20,x5
subs x15,x15,x19
sbc x16,x16,xzr
mul x21,x15,x6
umulh x19,x21,x5
sub x16,x16,x19
mul x22,x16,x6
stp x20,x21,[\dst]
str x22,[\dst,#16]
.endm
//@seg r4_harvey4p_x8
seg_r4_harvey4p_x8:
.Lr4h4p:
.rept 4
ldp x5,x16,[x0]
ldp x6,x17,[x1]
ldp x7,x25,[x2]
ldp x8,x26,[x3]
H4B x5,x6,x7,x8
H4B x16,x17,x25,x26
stp x5,x16,[x0],#16
stp x6,x17,[x1],#16
stp x7,x25,[x2],#16
stp x8,x26,[x3],#16
.endr
cmp x0,x24
b.lo .Lr4h4p
//@end
//@seg ntt_pwise_mont_u
seg_ntt_pwise_mont_u:
.Lpwu:
.rept 2
ldp x3,x9,[x0],#16
ldp x4,x10,[x1],#16
PWMU x3,x4,x6
PWMU x9,x10,x11
stp x6,x11,[x2],#16
.endr
cmp x0,x24
b.lo .Lpwu
//@end
//@seg ntt3_crt_garner_u
seg_ntt3_crt_garner_u:
.Lc3u:
G3_HEAD
subs x8,x4,x21
csel x7,x8,x4,hs
subs x8,x7,x21
csel x7,x8,x7,hs
G3_SUBM x25,x26
subs x8,x5,x21
csel x7,x8,x5,hs
G3_SUBM x27,x28
G3_TAIL .Lc3u
//@end
//@seg r4_harvey1p_x8
seg_r4_harvey1p_x8:
.Lr4h1p:
.rept 4
ldp x5,x16,[x0]
ldp x6,x17,[x1]
ldp x7,x25,[x2]
ldp x8,x26,[x3]
H1B x5,x6,x7,x8
H1B x16,x17,x25,x26
stp x5,x16,[x0],#16
stp x6,x17,[x1],#16
stp x7,x25,[x2],#16
stp x8,x26,[x3],#16
.endr
cmp x0,x24
b.lo .Lr4h1p
//@end
//@seg ntt3_crt_garner_u56
seg_ntt3_crt_garner_u56:
.Lc3u56:
G3_HEAD
add x9,x21,x21
subs x8,x4,x9
csel x7,x8,x4,hs
subs x8,x7,x21
csel x7,x8,x7,hs
G3_SUBM x25,x26
subs x8,x5,x9
csel x7,x8,x5,hs
subs x8,x7,x21
csel x7,x8,x7,hs
G3_SUBM x27,x28
G3_TAIL .Lc3u56
//@end

.globl _desc_bound_q2_line8
_desc_bound_q2_line8:
madd x6,x0,x3,x1
madd x7,x6,x3,x2
madd x6,x0,x3,x6
add x8,x7,#1
cmp x4,#1
b.ne .Ldb_gt1
lsr x9,x7,#63
strb w9,[x5]
ret
.Ldb_gt1:
add x19,x4,#7
lsr x19,x19,#3
subs x20,xzr,x4
and x20,x20,#7
sub x21,x4,#1
cmp x6,#0
b.lt .Ldb_bneg
cmp x8,#0
b.gt .Ldb_empty
b.eq .Ldb_k0
mov x9,x6
sub x13,xzr,x8
mul x11,x9,x9
umulh x12,x9,x9
mul x14,x0,x13
umulh x15,x0,x13
lsl x15,x15,#2
lsr x16,x14,#62
orr x15,x15,x16
lsl x14,x14,#2
b .Ldb_addp
.Ldb_bneg:
sub x9,xzr,x6
mul x11,x9,x9
umulh x12,x9,x9
asr x10,x8,#63
eor x13,x8,x10
sub x13,x13,x10
mul x14,x0,x13
umulh x15,x0,x13
lsl x15,x15,#2
lsr x16,x14,#62
orr x15,x15,x16
lsl x14,x14,#2
cbnz x10,.Ldb_addp
subs x11,x11,x14
sbcs x12,x12,x15
b.lo .Ldb_empty
b .Ldb_sqrt
.Ldb_addp:
adds x11,x11,x14
adcs x12,x12,x15
.Ldb_sqrt:
cbnz x12,.Ldb_sqhi
cbz x11,.Ldb_sqz
clz x14,x11
and x14,x14,#62
lsl x15,x11,x14
lsr x14,x14,#1
mov x13,#0
b .Ldb_newt
.Ldb_sqz:
lsr x14,x9,#1
b .Ldb_rneg
.Ldb_sqhi:
clz x14,x12
and x14,x14,#62
cbz x14,.Ldb_sqh0
mov x13,#64
sub x13,x13,x14
lsl x15,x12,x14
lsr x16,x11,x13
orr x15,x15,x16
b .Ldb_sqh1
.Ldb_sqh0:
mov x15,x12
.Ldb_sqh1:
lsr x14,x14,#1
mov x13,#32
sub x14,x13,x14
mov x13,#1
.Ldb_newt:
mov x17,#3
lsl x17,x17,#30
.rept 4
udiv x16,x15,x17
add x17,x17,x16
lsr x17,x17,#1
.endr
cmp x6,#0
b.lt .Ldb_hish
sub x17,x17,#1
cbnz x13,.Ldb_lshl
lsr x17,x17,x14
b .Ldb_rpos
.Ldb_lshl:
lsl x17,x17,x14
.Ldb_rpos:
adds x14,x9,x17
adc x15,xzr,xzr
lsr x14,x14,#1
orr x14,x14,x15,lsl #63
cbnz x14,.Ldb_rp1
mov x14,#1
.Ldb_rp1:
mov x23,#0
sub x15,xzr,x8
udiv x24,x15,x14
cmp x24,x21
csel x24,x21,x24,hi
b .Ldb_phi_dn
.Ldb_hish:
cbnz x13,.Ldb_hshl
lsr x17,x17,x14
add x17,x17,#1
adds x14,x9,x17
adc x15,xzr,xzr
adds x14,x14,#1
adc x15,x15,xzr
lsr x14,x14,#1
orr x14,x14,x15,lsl #63
b .Ldb_rneg
.Ldb_hshl:
add x17,x17,#1
sub x14,x14,#1
lsl x17,x17,x14
add x15,x9,#1
lsr x15,x15,#1
add x14,x15,x17
.Ldb_rneg:
udiv x24,x14,x0
cmp x24,x21
csel x24,x21,x24,hi
cmp x8,#0
b.le .Ldb_kl0
udiv x23,x8,x14
cmp x23,x21
csel x23,x21,x23,hi
.Ldb_plo_up:
cmp x23,x24
b.hi .Ldb_empty
madd x16,x0,x23,x6
madd x16,x16,x23,x8
cmp x16,#0
b.le .Ldb_phi_dn
add x23,x23,#1
b .Ldb_plo_up
.Ldb_kl0:
mov x23,#0
.Ldb_phi_dn:
cmp x24,x23
b.lo .Ldb_empty
madd x16,x0,x24,x6
madd x16,x16,x24,x8
cmp x16,#0
b.le .Ldb_fill
sub x24,x24,#1
b .Ldb_phi_dn
.Ldb_k0:
mov x23,#0
mov x24,#0
b .Ldb_fill
.Ldb_empty:
mov x15,x19
DB_F4 wzr,Ldb_ez
ret
.Ldb_fill:
lsr x10,x23,#3
lsr x11,x24,#3
and x14,x23,#7
mov x12,#255
lsr x12,x12,x14
and x14,x24,#7
mov x13,#127
lsr x13,x13,x14
eor x13,x13,#255
mov x15,x10
DB_F4 wzr,Ldb_lz
sub x16,x19,#1
cmp x10,x11
b.ne .Ldb_twob
and x12,x12,x13
cmp x10,x16
b.ne .Ldb_sb_s
lsr x12,x12,x20
.Ldb_sb_s:
strb w12,[x5],#1
b .Ldb_tz
.Ldb_twob:
strb w12,[x5],#1
sub x15,x11,x10
sub x15,x15,#1
mov x14,#255
DB_F4 w14,Ldb_mf
cmp x11,x16
b.ne .Ldb_bhi_s
lsr x13,x13,x20
.Ldb_bhi_s:
strb w13,[x5],#1
.Ldb_tz:
sub x15,x16,x11
DB_F4 wzr,Ldb_tz
ret
.globl _seg_mont4_cios
_seg_mont4_cios:
ldp x8,x9,[x0]
ldp x10,x11,[x0,#16]
ldr x5,[x1,#0]
mul x12,x8,x5
umulh x13,x8,x5
mul x6,x9,x5
umulh x14,x9,x5
adds x13,x13,x6
mul x6,x10,x5
umulh x15,x10,x5
adcs x14,x14,x6
mul x6,x11,x5
umulh x16,x11,x5
adcs x15,x15,x6
adc x16,x16,xzr
M4_RED
M4_R #8
M4_R #16
M4_R #24
ldp x6,x7,[x2]
ldp x0,x5,[x2,#16]
subs x16,x12,x6
sbcs x17,x13,x7
sbcs x6,x14,x0
sbcs x7,x15,x5
csel x12,x16,x12,hs
csel x13,x17,x13,hs
csel x14,x6,x14,hs
csel x15,x7,x15,hs
stp x12,x13,[x4]
stp x14,x15,[x4,#16]
ret
.macro BV_LS64
ld64b x10,[x0]
ld64b x20,[x1]
mul x4,x2,x20
umulh x5,x2,x20
madd x5,x2,x21,x5
madd x5,x3,x20,x5
subs x10,x10,x4
sbc x11,x11,x5
mul x4,x2,x22
umulh x5,x2,x22
madd x5,x2,x23,x5
madd x5,x3,x22,x5
subs x12,x12,x4
sbc x13,x13,x5
mul x4,x2,x24
umulh x5,x2,x24
madd x5,x2,x25,x5
madd x5,x3,x24,x5
subs x14,x14,x4
sbc x15,x15,x5
mul x4,x2,x26
umulh x5,x2,x26
madd x5,x2,x27,x5
madd x5,x3,x26,x5
subs x16,x16,x4
sbc x17,x17,x5
st64b x10,[x0]
.endm
.macro BV_T1 off
ldp x10,x11,[x0,#\off]
ldp x20,x21,[x1,#\off]
mul x4,x2,x20
umulh x5,x2,x20
madd x5,x2,x21,x5
madd x5,x3,x20,x5
subs x10,x10,x4
sbc x11,x11,x5
stp x10,x11,[x0,#\off]
.endm
.globl _bareiss_vec_sub2x2_1
_bareiss_vec_sub2x2_1:
BV_T1 0
ret
.globl _bareiss_vec_sub2x2_2
_bareiss_vec_sub2x2_2:
BV_T1 0
BV_T1 16
ret
.globl _bareiss_vec_sub2x2_4
_bareiss_vec_sub2x2_4:
BV_LS64
ret
.globl _bareiss_vec_sub2x2_5
_bareiss_vec_sub2x2_5:
BV_LS64
BV_T1 64
ret
.globl _bareiss_vec_sub2x2_6
_bareiss_vec_sub2x2_6:
BV_LS64
BV_T1 64
BV_T1 80
ret
.globl _bareiss_vec_sub2x2_8
_bareiss_vec_sub2x2_8:
BV_LS64
add x0,x0,#64
add x1,x1,#64
BV_LS64
ret
.globl _bareiss_vec_sub2x2_9
_bareiss_vec_sub2x2_9:
BV_LS64
add x0,x0,#64
add x1,x1,#64
BV_LS64
BV_T1 64
ret
.globl _bareiss_vec_sub2x2_10
_bareiss_vec_sub2x2_10:
BV_LS64
add x0,x0,#64
add x1,x1,#64
BV_LS64
BV_T1 64
BV_T1 80
ret
.globl _bareiss_vec_sub2x2
_bareiss_vec_sub2x2:
BV_LS64
add x0,x0,#64
add x1,x1,#64
BV_LS64
add x0,x0,#64
add x1,x1,#64
BV_LS64
ret
.globl _bareiss_div_u3d2_inv
_bareiss_div_u3d2_inv:
mov x10,#0
cbz x6,.Ld32_ns
lsr x10,x2,x7
lsl x2,x2,x6
lsr x9,x1,x7
orr x2,x2,x9
lsl x1,x1,x6
lsr x9,x0,x7
orr x1,x1,x9
lsl x0,x0,x6
.Ld32_ns:
mul x14,x10,x20
umulh x15,x10,x20
adds x14,x14,x2
adc x3,x15,x10
msub x13,x3,x19,x2
mul x15,x3,x21
umulh x9,x3,x21
subs x11,x1,x15
sbc x13,x13,x9
add x3,x3,#1
subs x11,x11,x21
sbc x13,x13,x19
cmp x13,x14
b.lo .Ld32_1a
sub x3,x3,#1
adds x11,x11,x21
adc x13,x13,x19
.Ld32_1a:
subs x14,x11,x21
sbcs x15,x13,x19
b.lo .Ld32_1b
add x3,x3,#1
mov x11,x14
mov x13,x15
.Ld32_1b:
mul x14,x13,x20
umulh x15,x13,x20
adds x14,x14,x11
adc x12,x15,x13
msub x13,x12,x19,x11
mul x15,x12,x21
umulh x9,x12,x21
subs x11,x0,x15
sbc x13,x13,x9
add x0,x12,#1
subs x11,x11,x21
sbc x13,x13,x19
cmp x13,x14
b.lo .Ld32_2a
sub x0,x0,#1
mov x1,x3
ret
.Ld32_2a:
subs xzr,x11,x21
sbcs xzr,x13,x19
cinc x0,x0,hs
mov x1,x3
ret
.globl _bareiss_div_u2d1_inv
_bareiss_div_u2d1_inv:
udiv x1,x3,x2
msub x10,x1,x2,x3
cbz x6,.Ld21_ns
lsl x10,x10,x6
lsr x9,x0,x7
orr x10,x10,x9
lsl x0,x0,x6
.Ld21_ns:
mul x14,x10,x20
umulh x15,x10,x20
adds x14,x14,x0
adc x12,x15,x10
add x12,x12,#1
msub x13,x12,x19,x0
cmp x13,x14
b.ls .Ld21_1
sub x12,x12,#1
add x13,x13,x19
.Ld21_1:
cmp x13,x19
cinc x0,x12,hs
ret
.globl _bareiss_div_knuth
_bareiss_div_knuth:
sub x6,x4,#1
ldr x7,[x1,x6,lsl #3]
clz x8,x7
mov x9,#64
sub x9,x9,x8
cbz x8,.Ldk_nosh
DK_SH x1,x5,x4,.Ldk_shl
DK_SH x0,x0,x3,.Ldk_shn
str x11,[x0,x3,lsl #3]
mov x1,x5
b .Ldk_inv
.Ldk_nosh:
str xzr,[x0,x3,lsl #3]
.Ldk_inv:
ldr x19,[x1,x6,lsl #3]
mvn x10,x19
lsr x11,x19,#32
mov x12,#0xffffffff
DK_INV x10,x13,.Ldk_i1ok,.Ldk_i1fix
DK_INV x15,x10,.Ldk_i0ok,.Ldk_i0fix
orr x20,x10,x13,lsl #32
cmp x4,#1
b.eq .Ldk_d1_init
sub x10,x4,#2
ldr x21,[x1,x10,lsl #3]
sub x22,x3,x4
.Ldk_jloop:
add x23,x22,x4
ldr x10,[x0,x23,lsl #3]
sub x24,x23,#1
ldr x11,[x0,x24,lsl #3]
cmp x10,x19
b.lo .Ldk_qrnnd
mvn x12,xzr
adds x13,x11,x19
b.hs .Ldk_mulsub
b .Ldk_t2
.Ldk_qrnnd:
DK_QRNND .Ldk_q1,.Ldk_t2
sub x25,x24,#1
ldr x14,[x0,x25,lsl #3]
.Ldk_t2l:
mul x15,x12,x21
umulh x16,x12,x21
cmp x16,x13
b.lo .Ldk_mulsub
b.hi .Ldk_t2dec
cmp x15,x14
b.ls .Ldk_mulsub
.Ldk_t2dec:
sub x12,x12,#1
adds x13,x13,x19
b.lo .Ldk_t2l
.Ldk_mulsub:
add x25,x0,x22,lsl #3
mov x26,x1
mov x27,x4
mov x14,#0
.Ldk_ms:
ldr x15,[x26],#8
ldr x16,[x25]
mul x17,x12,x15
umulh x13,x12,x15
adds x17,x17,x14
adc x14,x13,xzr
subs x16,x16,x17
cinc x14,x14,lo
str x16,[x25],#8
subs x27,x27,#1
b.ne .Ldk_ms
ldr x16,[x25]
subs x16,x16,x14
str x16,[x25]
b.hs .Ldk_stq
sub x12,x12,#1
add x25,x0,x22,lsl #3
mov x26,x1
mov x27,x4
adds xzr,xzr,xzr
.Ldk_ab:
ldr x15,[x26],#8
ldr x16,[x25]
adcs x16,x16,x15
str x16,[x25],#8
sub x27,x27,#1
cbnz x27,.Ldk_ab
ldr x16,[x25]
adc x16,x16,xzr
str x16,[x25]
.Ldk_stq:
str x12,[x2,x22,lsl #3]
subs x22,x22,#1
b.ge .Ldk_jloop
ret
.Ldk_d1_init:
mov x22,x3
ldr x10,[x0,x22,lsl #3]
.Ldk_d1l:
sub x22,x22,#1
ldr x11,[x0,x22,lsl #3]
DK_QRNND .Ldk_d1a,.Ldk_d1b
str x12,[x2,x22,lsl #3]
mov x10,x13
cbnz x22,.Ldk_d1l
str x10,[x0]
ret
.macro U1_M2 a0,a1,m,r0,r1,r2
mul \r0,\a0,\m
umulh \r1,\a0,\m
mul x19,\a1,\m
umulh \r2,\a1,\m
adds \r1,\r1,x19
adc \r2,\r2,xzr
asr x19,\a1,#63
and x19,x19,\m
sub \r2,\r2,x19
.endm
.macro U1_SH_DIV2 dst,lbl
cbz x7,\lbl
lsr x14,x14,x7
lsl x19,x15,x25
orr x14,x14,x19
lsr x15,x15,x7
lsl x19,x16,x25
orr x15,x15,x19
\lbl:
mul x20,x14,x6
umulh x19,x20,x5
sub x15,x15,x19
mul x21,x15,x6
stp x20,x21,[\dst]
.endm
.globl _bareiss_swap_u2d1
_bareiss_swap_u2d1:
ldp x8,x9,[x0]
ldp x11,x12,[x1]
mov x25,#64
sub x25,x25,x7
asr x26,x2,#63
U1_M2 x8,x9,x2,x14,x15,x16
and x20,x8,x26
and x21,x9,x26
subs x15,x15,x20
sbc x16,x16,x21
U1_M2 x11,x12,x3,x23,x20,x21
adds x14,x14,x23
adcs x15,x15,x20
adc x16,x16,x21
U1_SH_DIV2 x0,.Lu21_ns1
U1_M2 x8,x9,x4,x14,x15,x16
U1_M2 x11,x12,x2,x27,x20,x21
and x23,x11,x26
and x24,x12,x26
subs x20,x20,x23
sbc x21,x21,x24
subs x14,x14,x27
sbcs x15,x15,x20
sbc x16,x16,x21
U1_SH_DIV2 x1,.Lu21_ns2
ret
.macro U1_W1 ln
ldp x8,x9,[x0]
ldr x10,[x0,#16]
ldp x11,x12,[x1]
ldr x13,[x1,#16]
mov x25,#64
sub x25,x25,x7
asr x26,x2,#63
U1_M3 x8,x9,x10,x2,x14,x15,x16,x17
and x20,x8,x26
and x21,x9,x26
and x22,x10,x26
subs x15,x15,x20
sbcs x16,x16,x21
sbc x17,x17,x22
U1_M3 x11,x12,x13,x3,x23,x20,x21,x22
adds x14,x14,x23
adcs x15,x15,x20
adcs x16,x16,x21
adc x17,x17,x22
U1_SH_DIV x0,\ln
U1_M3 x8,x9,x10,x4,x14,x15,x16,x17
.endm
.macro U1_W2T ln
U1_M3 x11,x12,x13,x2,x27,x20,x21,x22
and x23,x11,x26
and x24,x12,x26
and x19,x13,x26
subs x20,x20,x23
sbcs x21,x21,x24
sbc x22,x22,x19
subs x14,x14,x27
sbcs x15,x15,x20
sbcs x16,x16,x21
sbc x17,x17,x22
U1_SH_DIV x1,\ln
ret
.endm
.globl _bareiss_swap_u3d1
_bareiss_swap_u3d1:
U1_W1 .Lu1_ns1
U1_W2T .Lu1_ns2
.globl _bareiss_swap_u3d1g2
_bareiss_swap_u3d1g2:
U1_W1 .Lu1g_ns1
mul x19,x8,x28
umulh x23,x8,x28
adds x15,x15,x19
mul x19,x9,x28
umulh x24,x9,x28
adcs x23,x23,x19
adc x24,x24,xzr
adds x16,x16,x23
adc x17,x17,x24
madd x17,x10,x28,x17
U1_W2T .Lu1g_ns2
.macro MS a,m,h,r
mul x19,\a,\m
umulh \h,\a,\m
adcs \r,\r,x19
.endm
.macro SR d,n,s,r
lsr \d,\d,\s
lsl x19,\n,\r
orr \d,\d,x19
.endm
.macro H1C a,b,c
mul x19,\a,x28
umulh x30,x19,x26
subs \b,\b,x30
sbc \c,\c,xzr
mul x30,\b,x28
umulh x2,x30,x26
sub \c,\c,x2
mul x2,\c,x28
.endm
.macro U2L_MUL4 a0,a1,a2,m0,m1
mul x13,\a0,\m0
umulh x14,\a0,\m0
mul x19,\a1,\m0
umulh x15,\a1,\m0
adds x14,x14,x19
MS \a2,\m0,x16,x15
adc x16,x16,xzr
mul x19,\a0,\m1
umulh x30,\a0,\m1
adds x14,x14,x19
MS \a1,\m1,x2,x30
adc x2,x2,xzr
adds x15,x15,x30
adc x16,x16,x2
madd x16,\a2,\m1,x16
.endm
.macro U2L_ADD4 a0,a1,a2,m0,m1
mul x19,\a0,\m0
umulh x30,\a0,\m0
adds x13,x13,x19
MS \a1,\m0,x2,x30
MS \a2,\m0,x17,x2
adc x17,x17,xzr
adds x14,x14,x30
adcs x15,x15,x2
adc x16,x16,x17
mul x19,\a0,\m1
umulh x30,\a0,\m1
adds x14,x14,x19
MS \a1,\m1,x2,x30
adc x2,x2,xzr
adds x15,x15,x30
adc x16,x16,x2
madd x16,\a2,\m1,x16
.endm
.macro U2L_SUB4 a0,a1,a2,m0,m1
mul x19,\a0,\m0
umulh x30,\a0,\m0
mul x2,\a1,\m0
umulh x17,\a1,\m0
adds x30,x30,x2
mul x2,\a2,\m0
umulh x12,\a2,\m0
adcs x17,x17,x2
adc x12,x12,xzr
subs x13,x13,x19
sbcs x14,x14,x30
sbcs x15,x15,x17
sbc x16,x16,x12
mul x19,\a0,\m1
umulh x30,\a0,\m1
mul x2,\a1,\m1
umulh x17,\a1,\m1
adds x30,x30,x2
adc x17,x17,xzr
madd x17,\a2,\m1,x17
subs x14,x14,x19
sbcs x15,x15,x30
sbc x16,x16,x17
.endm
.macro U2L_DIV dst,ln
cbz x29,\ln
mov x12,#64
sub x12,x12,x29
SR x13,x14,x29,x12
SR x14,x15,x29,x12
SR x15,x16,x29,x12
\ln:
mul x19,x13,x28
umulh x30,x19,x26
subs x14,x14,x30
sbc x15,x15,xzr
mul x30,x19,x27
umulh x2,x19,x27
subs x14,x14,x30
sbc x15,x15,x2
mul x30,x14,x28
umulh x2,x30,x26
sub x15,x15,x2
msub x15,x30,x27,x15
mul x2,x15,x28
stp x19,x30,[\dst]
str x2,[\dst,#16]
.endm
.macro U2H_MUL5 a0,a1,a2,m0,m1
mul x13,\a0,\m0
umulh x14,\a0,\m0
mul x19,\a1,\m0
umulh x15,\a1,\m0
adds x14,x14,x19
MS \a2,\m0,x16,x15
adc x16,x16,xzr
mul x19,\a0,\m1
umulh x30,\a0,\m1
adds x14,x14,x19
MS \a1,\m1,x2,x30
MS \a2,\m1,x12,x2
adc x12,x12,xzr
adds x15,x15,x30
adcs x16,x16,x2
adc x17,x12,xzr
.endm
.macro U2H_DIV1 dst,ln
cbz x29,\ln
SR x14,x15,x29,x27
SR x15,x16,x29,x27
SR x16,x17,x29,x27
\ln:
H1C x14,x15,x16
stp x19,x30,[\dst]
str x2,[\dst,#16]
.endm
.globl _bareiss_swap_u3d2
_bareiss_swap_u3d2:
ldp x3,x4,[x0]
ldr x5,[x0,#16]
ldp x6,x7,[x1]
ldr x8,[x1,#16]
ld64b x20,[x2]
ldp x28,x29,[x2,#64]
asr x9,x5,#63
asr x10,x8,#63
asr x11,x21,#63
tbnz x29,#6,.Lu2_hi
U2L_MUL4 x3,x4,x5,x20,x21
and x19,x20,x9
sub x16,x16,x19
and x19,x3,x11
and x30,x4,x11
subs x15,x15,x19
sbc x16,x16,x30
U2L_ADD4 x6,x7,x8,x22,x23
and x19,x22,x10
sub x16,x16,x19
U2L_DIV x0,.Lu2_l1
U2L_MUL4 x3,x4,x5,x24,x25
and x19,x24,x9
sub x16,x16,x19
U2L_SUB4 x6,x7,x8,x20,x21
and x19,x20,x10
add x16,x16,x19
and x19,x6,x11
and x30,x7,x11
adds x15,x15,x19
adc x16,x16,x30
U2L_DIV x1,.Lu2_l2
ret
.Lu2_hi:
and x29,x29,#63
mov x27,#64
sub x27,x27,x29
U2H_MUL5 x3,x4,x5,x20,x21
and x19,x20,x9
and x30,x21,x9
subs x16,x16,x19
sbc x17,x17,x30
and x19,x3,x11
and x30,x4,x11
and x2,x5,x11
subs x15,x15,x19
sbcs x16,x16,x30
sbc x17,x17,x2
mul x19,x6,x22
umulh x30,x6,x22
adds x13,x13,x19
MS x7,x22,x2,x30
MS x8,x22,x12,x2
adc x12,x12,xzr
adds x14,x14,x30
adcs x15,x15,x2
adcs x16,x16,x12
adc x17,x17,xzr
mul x19,x6,x23
umulh x30,x6,x23
adds x14,x14,x19
MS x7,x23,x2,x30
MS x8,x23,x12,x2
adc x12,x12,xzr
adds x15,x15,x30
adcs x16,x16,x2
adc x17,x17,x12
and x19,x22,x10
and x30,x23,x10
subs x16,x16,x19
sbc x17,x17,x30
U2H_DIV1 x0,.Lu2_h1
U2H_MUL5 x3,x4,x5,x24,x25
and x19,x24,x9
and x30,x25,x9
subs x16,x16,x19
sbc x17,x17,x30
mul x19,x6,x20
umulh x30,x6,x20
mul x2,x7,x20
umulh x12,x7,x20
adds x30,x30,x2
mul x2,x8,x20
umulh x22,x8,x20
adcs x12,x12,x2
adc x22,x22,xzr
subs x13,x13,x19
sbcs x14,x14,x30
sbcs x15,x15,x12
sbcs x16,x16,x22
sbc x17,x17,xzr
mul x19,x6,x21
umulh x30,x6,x21
mul x2,x7,x21
umulh x12,x7,x21
adds x30,x30,x2
mul x2,x8,x21
umulh x22,x8,x21
adcs x12,x12,x2
adc x22,x22,xzr
subs x14,x14,x19
sbcs x15,x15,x30
sbcs x16,x16,x12
sbc x17,x17,x22
and x19,x20,x10
and x30,x21,x10
adds x16,x16,x19
adc x17,x17,x30
and x19,x6,x11
and x30,x7,x11
and x2,x8,x11
adds x15,x15,x19
adcs x16,x16,x30
adc x17,x17,x2
U2H_DIV1 x1,.Lu2_h2
ret
.macro U4L_MUL5 a0,a1,a2,a3,m0,m1
mul x11,\a0,\m0
umulh x12,\a0,\m0
mul x19,\a1,\m0
umulh x13,\a1,\m0
adds x12,x12,x19
MS \a2,\m0,x14,x13
MS \a3,\m0,x15,x14
adc x15,x15,xzr
mul x19,\a0,\m1
umulh x24,\a0,\m1
adds x12,x12,x19
MS \a1,\m1,x25,x24
MS \a2,\m1,x30,x25
adc x30,x30,xzr
adds x13,x13,x24
adcs x14,x14,x25
adc x15,x15,x30
madd x15,\a3,\m1,x15
.endm
.macro U4L_ADD5 a0,a1,a2,a3,m0,m1
mul x19,\a0,\m0
umulh x24,\a0,\m0
adds x11,x11,x19
MS \a1,\m0,x25,x24
MS \a2,\m0,x30,x25
MS \a3,\m0,x17,x30
adc x17,x17,xzr
adds x12,x12,x24
adcs x13,x13,x25
adcs x14,x14,x30
adc x15,x15,x17
mul x19,\a0,\m1
umulh x24,\a0,\m1
adds x12,x12,x19
MS \a1,\m1,x25,x24
MS \a2,\m1,x30,x25
adc x30,x30,xzr
adds x13,x13,x24
adcs x14,x14,x25
adc x15,x15,x30
madd x15,\a3,\m1,x15
.endm
.macro U4L_SUB5 a0,a1,a2,a3,m0,m1
mul x19,\a0,\m0
umulh x24,\a0,\m0
mul x17,\a1,\m0
umulh x25,\a1,\m0
adds x24,x24,x17
mul x17,\a2,\m0
umulh x30,\a2,\m0
adcs x25,x25,x17
mul x17,\a3,\m0
umulh x16,\a3,\m0
adcs x30,x30,x17
adc x16,x16,xzr
subs x11,x11,x19
sbcs x12,x12,x24
sbcs x13,x13,x25
sbcs x14,x14,x30
sbc x15,x15,x16
mul x19,\a0,\m1
umulh x24,\a0,\m1
mul x17,\a1,\m1
umulh x25,\a1,\m1
adds x24,x24,x17
mul x17,\a2,\m1
umulh x30,\a2,\m1
adcs x25,x25,x17
adc x30,x30,xzr
madd x30,\a3,\m1,x30
subs x12,x12,x19
sbcs x13,x13,x24
sbcs x14,x14,x25
sbc x15,x15,x30
.endm
.macro U4L_DIV dst,ln
cbz x29,\ln
mov x17,#64
sub x17,x17,x29
SR x11,x12,x29,x17
SR x12,x13,x29,x17
SR x13,x14,x29,x17
SR x14,x15,x29,x17
\ln:
mul x24,x11,x28
umulh x19,x24,x26
subs x12,x12,x19
sbcs x13,x13,xzr
sbc x14,x14,xzr
mul x19,x24,x27
umulh x30,x24,x27
subs x12,x12,x19
sbcs x13,x13,x30
sbc x14,x14,xzr
mul x25,x12,x28
umulh x19,x25,x26
subs x13,x13,x19
sbc x14,x14,xzr
mul x19,x25,x27
umulh x30,x25,x27
subs x13,x13,x19
sbc x14,x14,x30
mul x17,x13,x28
umulh x19,x17,x26
sub x14,x14,x19
msub x14,x17,x27,x14
mul x19,x14,x28
stp x24,x25,[\dst]
stp x17,x19,[\dst,#16]
.endm
.macro U4H_MUL6 a0,a1,a2,a3,m0,m1
mul x11,\a0,\m0
umulh x12,\a0,\m0
mul x19,\a1,\m0
umulh x13,\a1,\m0
adds x12,x12,x19
MS \a2,\m0,x14,x13
MS \a3,\m0,x15,x14
adc x15,x15,xzr
mul x19,\a0,\m1
umulh x24,\a0,\m1
adds x12,x12,x19
MS \a1,\m1,x25,x24
MS \a2,\m1,x30,x25
MS \a3,\m1,x16,x30
adc x16,x16,xzr
adds x13,x13,x24
adcs x14,x14,x25
adcs x15,x15,x30
adc x16,x16,xzr
.endm
.macro U4H_ADD6 a0,a1,a2,a3,m0,m1
mul x19,\a0,\m0
umulh x24,\a0,\m0
adds x11,x11,x19
MS \a1,\m0,x25,x24
MS \a2,\m0,x30,x25
MS \a3,\m0,x17,x30
adc x17,x17,xzr
adds x12,x12,x24
adcs x13,x13,x25
adcs x14,x14,x30
adcs x15,x15,x17
adc x16,x16,xzr
mul x19,\a0,\m1
umulh x24,\a0,\m1
adds x12,x12,x19
MS \a1,\m1,x25,x24
MS \a2,\m1,x30,x25
MS \a3,\m1,x17,x30
adc x17,x17,xzr
adds x13,x13,x24
adcs x14,x14,x25
adcs x15,x15,x30
adc x16,x16,x17
.endm
.macro U4H_DIV1 dst,ln
cbz x29,\ln
SR x12,x13,x29,x27
SR x13,x14,x29,x27
SR x14,x15,x29,x27
SR x15,x16,x29,x27
\ln:
mul x24,x12,x28
umulh x19,x24,x26
subs x13,x13,x19
sbcs x14,x14,xzr
sbc x15,x15,xzr
mul x25,x13,x28
umulh x19,x25,x26
subs x14,x14,x19
sbc x15,x15,xzr
mul x17,x14,x28
umulh x19,x17,x26
sub x15,x15,x19
mul x19,x15,x28
stp x24,x25,[\dst]
stp x17,x19,[\dst,#16]
.endm
.globl _bareiss_swap_u4d2
_bareiss_swap_u4d2:
ldp x3,x4,[x0]
ldp x5,x6,[x0,#16]
ldp x7,x8,[x1]
ldp x9,x10,[x1,#16]
ldp x20,x21,[x2]
ldp x22,x23,[x2,#16]
ldp x26,x27,[x2,#48]
ldp x28,x29,[x2,#64]
tbnz x29,#6,.Lu4_hi
U4L_MUL5 x3,x4,x5,x6,x20,x21
asr x17,x6,#63
and x19,x20,x17
sub x15,x15,x19
asr x17,x21,#63
and x19,x3,x17
and x24,x4,x17
and x25,x5,x17
subs x13,x13,x19
sbcs x14,x14,x24
sbc x15,x15,x25
U4L_ADD5 x7,x8,x9,x10,x22,x23
asr x17,x10,#63
and x19,x22,x17
sub x15,x15,x19
U4L_DIV x0,.Lu4_l1
ldp x22,x23,[x2,#32]
U4L_MUL5 x3,x4,x5,x6,x22,x23
asr x17,x6,#63
and x19,x22,x17
sub x15,x15,x19
U4L_SUB5 x7,x8,x9,x10,x20,x21
asr x17,x10,#63
and x19,x20,x17
add x15,x15,x19
asr x17,x21,#63
and x19,x7,x17
and x24,x8,x17
and x25,x9,x17
adds x13,x13,x19
adcs x14,x14,x24
adc x15,x15,x25
U4L_DIV x1,.Lu4_l2
ret
.Lu4_hi:
and x29,x29,#63
mov x27,#64
sub x27,x27,x29
U4H_MUL6 x3,x4,x5,x6,x20,x21
asr x17,x6,#63
and x19,x20,x17
and x24,x21,x17
subs x15,x15,x19
sbc x16,x16,x24
asr x17,x21,#63
and x19,x3,x17
and x24,x4,x17
and x25,x5,x17
and x30,x6,x17
subs x13,x13,x19
sbcs x14,x14,x24
sbcs x15,x15,x25
sbc x16,x16,x30
U4H_ADD6 x7,x8,x9,x10,x22,x23
asr x17,x10,#63
and x19,x22,x17
and x24,x23,x17
subs x15,x15,x19
sbc x16,x16,x24
U4H_DIV1 x0,.Lu4_h1
ldp x22,x23,[x2,#32]
U4H_MUL6 x3,x4,x5,x6,x22,x23
asr x17,x6,#63
and x19,x22,x17
and x24,x23,x17
subs x15,x15,x19
sbc x16,x16,x24
mul x19,x7,x20
umulh x24,x7,x20
mul x17,x8,x20
umulh x25,x8,x20
adds x24,x24,x17
mul x17,x9,x20
umulh x30,x9,x20
adcs x25,x25,x17
mul x17,x10,x20
umulh x22,x10,x20
adcs x30,x30,x17
adc x22,x22,xzr
subs x11,x11,x19
sbcs x12,x12,x24
sbcs x13,x13,x25
sbcs x14,x14,x30
sbcs x15,x15,x22
sbc x16,x16,xzr
mul x19,x7,x21
umulh x24,x7,x21
mul x17,x8,x21
umulh x25,x8,x21
adds x24,x24,x17
mul x17,x9,x21
umulh x30,x9,x21
adcs x25,x25,x17
mul x17,x10,x21
umulh x22,x10,x21
adcs x30,x30,x17
adc x22,x22,xzr
subs x12,x12,x19
sbcs x13,x13,x24
sbcs x14,x14,x25
sbcs x15,x15,x30
sbc x16,x16,x22
asr x17,x10,#63
and x19,x20,x17
and x24,x21,x17
adds x15,x15,x19
adc x16,x16,x24
asr x17,x21,#63
and x19,x7,x17
and x24,x8,x17
and x25,x9,x17
and x30,x10,x17
adds x13,x13,x19
adcs x14,x14,x24
adcs x15,x15,x25
adc x16,x16,x30
U4H_DIV1 x1,.Lu4_h2
ret
.macro EX_M8S a,ml,h,r
mul x30,\a,\ml
umulh \h,\a,\ml
adcs \r,\r,x30
.endm
.macro EX_M8 a0,a1,a2,a3,a4,a5,a6,a7,ml,r0,r1,r2,r3,r4,r5,r6,r7,r8
mul \r0,\a0,\ml
umulh \r1,\a0,\ml
mul x30,\a1,\ml
umulh \r2,\a1,\ml
adds \r1,\r1,x30
EX_M8S \a2,\ml,\r3,\r2
EX_M8S \a3,\ml,\r4,\r3
EX_M8S \a4,\ml,\r5,\r4
EX_M8S \a5,\ml,\r6,\r5
EX_M8S \a6,\ml,\r7,\r6
EX_M8S \a7,\ml,\r8,\r7
adc \r8,\r8,xzr
.endm
.globl _exact_mac8x1
_exact_mac8x1:
ld64b x8,[x1]
EX_M8 x8,x9,x10,x11,x12,x13,x14,x15,x2,x19,x20,x21,x22,x23,x24,x25,x26,x27
asr x3,x15,#63
and x3,x2,x3
sub x27,x27,x3
asr x4,x2,#63
cbz x4,.Lem_p
subs x20,x20,x8
sbcs x21,x21,x9
sbcs x22,x22,x10
sbcs x23,x23,x11
sbcs x24,x24,x12
sbcs x25,x25,x13
sbcs x26,x26,x14
sbc x27,x27,x15
.Lem_p:
ld64b x8,[x0]
ldr x16,[x0,#64]
adds x8,x8,x19
adcs x9,x9,x20
adcs x10,x10,x21
adcs x11,x11,x22
adcs x12,x12,x23
adcs x13,x13,x24
adcs x14,x14,x25
adcs x15,x15,x26
adc x16,x16,x27
st64b x8,[x0]
str x16,[x0,#64]
ret
.globl _exact_mul16x1
_exact_mul16x1:
ld64b x8,[x0]
EX_M8 x8,x9,x10,x11,x12,x13,x14,x15,x1,x20,x21,x22,x23,x24,x25,x26,x27,x28
st64b x20,[x2]
add x4,x0,#64
ld64b x8,[x4]
EX_M8 x8,x9,x10,x11,x12,x13,x14,x15,x1,x20,x21,x22,x23,x24,x25,x26,x27,x29
adds x20,x20,x28
adcs x21,x21,xzr
adcs x22,x22,xzr
adcs x23,x23,xzr
adcs x24,x24,xzr
adcs x25,x25,xzr
adcs x26,x26,xzr
adcs x27,x27,xzr
adc x29,x29,xzr
add x4,x2,#64
st64b x20,[x4]
str x29,[x2,#128]
ret
.macro Q2 op,a,b1,d1,b2,d2
\op x29,\a,\b1
adcs \d1,\d1,x29
\op x29,\a,\b2
adcs \d2,\d2,x29
.endm
.macro QA op,a,b,d,c
\op x29,\a,\b
\c \d,\d,x29
.endm
.macro D2 a,b
adcs \a,\a,\a
adcs \b,\b,\b
.endm
.macro QD a,r0,r1
mul x29,\a,\a
umulh x30,\a,\a
adcs \r0,\r0,x29
adcs \r1,\r1,x30
.endm
.globl _exact_sq8
_exact_sq8:
ld64b x8,[x0]
mul x3,x8,x9
umulh x4,x8,x9
mul x29,x8,x10
umulh x5,x8,x10
adds x4,x4,x29
EX_M8S x11,x8,x6,x5
EX_M8S x12,x8,x7,x6
EX_M8S x13,x8,x16,x7
EX_M8S x14,x8,x17,x16
EX_M8S x15,x8,x20,x17
adc x20,x20,xzr
QA mul,x9,x10,x5,adds
Q2 mul,x9,x11,x6,x12,x7
Q2 mul,x9,x13,x16,x14,x17
QA mul,x9,x15,x20,adcs
adc x21,xzr,xzr
QA umulh,x9,x10,x6,adds
Q2 umulh,x9,x11,x7,x12,x16
Q2 umulh,x9,x13,x17,x14,x20
QA umulh,x9,x15,x21,adc
QA mul,x10,x11,x7,adds
Q2 mul,x10,x12,x16,x13,x17
Q2 mul,x10,x14,x20,x15,x21
adc x22,xzr,xzr
QA umulh,x10,x11,x16,adds
Q2 umulh,x10,x12,x17,x13,x20
QA umulh,x10,x14,x21,adcs
QA umulh,x10,x15,x22,adc
QA mul,x11,x12,x17,adds
Q2 mul,x11,x13,x20,x14,x21
QA mul,x11,x15,x22,adcs
adc x23,xzr,xzr
QA umulh,x11,x12,x20,adds
Q2 umulh,x11,x13,x21,x14,x22
QA umulh,x11,x15,x23,adc
QA mul,x12,x13,x21,adds
Q2 mul,x12,x14,x22,x15,x23
adc x24,xzr,xzr
QA umulh,x12,x13,x22,adds
QA umulh,x12,x14,x23,adcs
QA umulh,x12,x15,x24,adc
QA mul,x13,x14,x23,adds
QA mul,x13,x15,x24,adcs
adc x25,xzr,xzr
QA umulh,x13,x14,x24,adds
QA umulh,x13,x15,x25,adc
QA mul,x14,x15,x25,adds
umulh x29,x14,x15
adc x26,x29,xzr
adds x3,x3,x3
D2 x4,x5
D2 x6,x7
D2 x16,x17
D2 x20,x21
D2 x22,x23
D2 x24,x25
adcs x26,x26,x26
adc x27,xzr,xzr
mul x2,x8,x8
umulh x29,x8,x8
adds x3,x3,x29
QD x9,x4,x5
QD x10,x6,x7
QD x11,x16,x17
QD x12,x20,x21
QD x13,x22,x23
QD x14,x24,x25
mul x29,x15,x15
umulh x30,x15,x15
adcs x26,x26,x29
adc x27,x27,x30
stp x2,x3,[x1]
stp x4,x5,[x1,#16]
stp x6,x7,[x1,#32]
stp x16,x17,[x1,#48]
add x28,x1,#64
st64b x20,[x28]
ret
.globl _exact_div1w
_exact_div1w:
sub x4,x2,#1
sub x5,x2,#2
ldr x10,[x0,x2,lsl #3]
ldr x11,[x0,x4,lsl #3]
cbz x3,.Led_ns
ldr x6,[x0,x5,lsl #3]
mov x7,#64
sub x7,x7,x3
lsl x10,x10,x3
lsr x8,x11,x7
orr x10,x10,x8
lsl x11,x11,x3
lsr x8,x6,x7
orr x11,x11,x8
.Led_ns:
DK_QRNND .Led_q1,.Led_q2
mov x9,x12
mov x10,#0
mov x14,#0
.Led_sub:
ldr x11,[x1,x10,lsl #3]
ldr x12,[x0,x10,lsl #3]
mul x13,x9,x11
umulh x16,x9,x11
adds x13,x13,x14
adc x14,x16,xzr
subs x12,x12,x13
cinc x14,x14,lo
str x12,[x0,x10,lsl #3]
add x10,x10,#1
cmp x10,x2
b.lo .Led_sub
ldr x12,[x0,x2,lsl #3]
subs xzr,x12,x14
b.hs .Led_dn
sub x9,x9,#1
mov x10,#0
adds xzr,xzr,xzr
.Led_add:
ldr x11,[x1,x10,lsl #3]
ldr x12,[x0,x10,lsl #3]
adcs x12,x12,x11
str x12,[x0,x10,lsl #3]
add x10,x10,#1
sub x13,x2,x10
cbnz x13,.Led_add
.Led_dn:
mov x0,x9
ret
.macro U2F1_DIV dst,ln,lh,le
tbnz x29,#6,\lh
cbz x29,\ln
SR x13,x14,x29,x23
SR x14,x15,x29,x23
SR x15,x16,x29,x23
\ln:
mul x19,x13,x28
umulh x30,x19,x26
subs x14,x14,x30
sbc x15,x15,xzr
mul x30,x19,x27
umulh x2,x19,x27
subs x14,x14,x30
sbc x15,x15,x2
mul x30,x14,x28
umulh x2,x30,x26
sub x15,x15,x2
mul x2,x30,x27
sub x15,x15,x2
mul x2,x15,x28
b \le
\lh:
and x17,x29,#63
cbz x17,\lh\()_0
SR x14,x15,x17,x23
SR x15,x16,x17,x23
asr x16,x16,x17
\lh\()_0:
H1C x14,x15,x16
\le:
stp x19,x30,[\dst]
str x2,[\dst,#16]
.endm
.globl _bareiss_swap_u3d2f1
_bareiss_swap_u3d2f1:
ldp x3,x4,[x0]
ldr x5,[x0,#16]
ldp x6,x7,[x1]
ldr x8,[x1,#16]
ld64b x20,[x2]
ldp x28,x29,[x2,#64]
asr x9,x5,#63
asr x10,x8,#63
asr x11,x21,#63
and x17,x29,#63
mov x23,#64
sub x23,x23,x17
U2L_MUL4 x3,x4,x5,x20,x21
and x19,x20,x9
sub x16,x16,x19
and x19,x3,x11
and x30,x4,x11
subs x15,x15,x19
sbc x16,x16,x30
mul x19,x6,x22
umulh x30,x6,x22
adds x13,x13,x19
MS x7,x22,x2,x30
MS x8,x22,x17,x2
adc x17,x17,xzr
adds x14,x14,x30
adcs x15,x15,x2
adc x16,x16,x17
and x19,x22,x10
sub x16,x16,x19
U2F1_DIV x0,.Lf1_l1,.Lf1_h1,.Lf1_e1
U2L_MUL4 x3,x4,x5,x24,x25
and x19,x24,x9
sub x16,x16,x19
U2L_SUB4 x6,x7,x8,x20,x21
and x19,x20,x10
add x16,x16,x19
and x19,x6,x11
and x30,x7,x11
adds x15,x15,x19
adc x16,x16,x30
U2F1_DIV x1,.Lf1_l2,.Lf1_h2,.Lf1_e2
ret
.globl _bareiss_chk_sr_d1
_bareiss_chk_sr_d1:
tbz x1,#63,.Lcs1_p
subs x0,xzr,x0
sbc x1,xzr,x1
.Lcs1_p:
adds x0,x0,x0
adc x1,x1,x1
subs xzr,x2,x0
sbcs xzr,xzr,x1
cinc x0,xzr,hs
ret
.globl _bareiss_chk_sr_d2
_bareiss_chk_sr_d2:
tbz x2,#63,.Lcs2_p
subs x0,xzr,x0
sbcs x1,xzr,x1
sbc x2,xzr,x2
.Lcs2_p:
adds x0,x0,x0
adcs x1,x1,x1
adc x2,x2,x2
subs xzr,x3,x0
sbcs xzr,x4,x1
sbcs xzr,xzr,x2
cinc x0,xzr,hs
ret
