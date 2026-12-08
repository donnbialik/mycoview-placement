
# Antonin et al. 2019 rebuild: check the paper's main groupings on the rebuilt ML tree (SH-aLRT support).
# Tree built in the cloud sandbox: MAFFT 7.221 --auto, Gblocks 0.91b (-b4=5 -b5=h), IQ-TREE 1.5.3 (TESTNEW, 2 partitions), SH-aLRT 1000.
import hashlib, json, re
TREE = '(Baeospora_myosura__AFTOL_ID_1799_PBM_2748_CU__DQ484063:0.0927502315,(((((((Clitocybe_ulmicola__TENN_029208_HOLOTYPE__NR_119887:0.0528450604,Porotheleum_fimbriatum__AFTOL_ID_1725_CBS_788_86__DQ490626:0.0461759806)100:0.056404,(((((((((Clitocybula_abundans__PRM_922903__LT854014:0.0000000000,Clitocybula_sp__WU_20008__LT854018:0.0000000000):0.000003,(Clitocybula_lacerata__PRM_951559_NEOTYPE__MK713541:0.0000000000,Clitocybula_lacerata__LE_262743__HM191748:0.0000000000):0.000002)94:0.006530,Clitocybula_sp__Halling_4598_NY__JF730324:0.0037425573)77.1:0.003209,((Clitocybula_abundans__PRM_899161__LT854015:0.0000023653,Clitocybula_lacerata__Bizio_16837__JF908760:0.0000020554)0:0.000002,((Clitocybula_abundans__PRM_899168__LT854016:0.0000028325,Clitocybula_lacerata__PRM_933893__LT854021:0.0000028325)0:0.000003,Clitocybula_lacerata__PRM_915404__LT854054:0.0000028325)0:0.000003)85.7:0.002833)85.9:0.005111,(Clitocybula_lacerata__WU_19575__LT854053:0.0000023653,(Clitocybula_lacerata__LE_6639__HM191746:0.0000020554,Clitocybula_lacerata__LE_262744__HM191747:0.0000020554)0:0.000002)90.3:0.004938)92.9:0.014874,Clitocybula_sp__CORT_5690__LT854024:0.0000025973)77.9:0.006135,(((Clitocybula_aff_lacerata__GRSM_77072__FJ596916:0.0000020554,Clitocybula_sp__TENN_60306_TFB12058__EU623637:0.0015058278)92.3:0.010167,((((Clitocybula_oculus__LIP_P_A_Moreau_CAN_13_50__LT854017:0.0010821951,(Clitocybula_oculus__BIOUG_24046_B03__KT695321:0.0000000000,Clitocybula_oculus__BIOUG_24046_E05__KT695404:0.0000000000):0.000002)0:0.000001,Clitocybula_oculus__3512__KM406971:0.0000020554)0:0.000001,Clitocybula_sp__ASM_10506_EIU__EU623638:0.0000020554)0:0.000002,((Clitocybula_oculus__PRM_934963__LT854020:0.0000023651,Clitocybula_oculus__PRM_935965__LT854034:0.0079975110)0:0.000002,Clitocybula_oculus__AFTOL_ID_1554_PBM_1156_WT__DQ192178:0.0000028325)0:0.000003)93.6:0.015507)51.7:0.010669,((Clitocybula_familia__PRM_921866__JF730327:0.0000028325,Clitocybula_familia__BRNM_736053__JF730328:0.0000028325)0:0.000003,Clitocybula_familia__PRM_935966__LT854033:0.0037541738)100:0.038110)88.4:0.007941)92.2:0.015087,((Hydropus_marginellus__AFTOL_ID_1720_PBM_2344_WT__DQ490627:0.0000028325,Hydropus_marginellus__OSC_112834__EU669314:0.0011373293)85.4:0.020086,Hydropus_fuliginarius__DAOM196062__AF261368:0.0676783155)99:0.069940)85.4:0.010256,(((Clitocybula_atrialba__AFTOL_ID_1529_PBM_1250_WT__DQ192179:0.0044257380,(((Gerronema_nemorale__KG_137__EU883594:0.0000028325,(Gerronema_nemorale__KACC_43600__EU883593:0.0000020554,Gerronema_subclavatum__Redhead_5175_DAOM__U66434:0.0017137242)0:0.000002)91.1:0.006871,((Trogia_infundibuliformis__KUN_HKAS56709__JQ031776:0.0032512865,Trogia_infundibuliformis__KUN_HKAS63661__JQ031775:0.0000028325)99.7:0.015353,((((Trogia_venenata__KUN_HKAS54710__JQ031772:0.0000023653,Trogia_venenata__MHHNU_8750__KX268227:0.0000020554)81:0.001068,Trogia_venenata__KUN_HKAS56421__JQ031771:0.0065360107)0:0.000003,Trogia_venenata__KUN_HKAS56679__JQ031773:0.0000028325)0:0.000002,Trogia_venenata__TC228__KT968080:0.0014948786)89:0.005372)99.7:0.016360)94.3:0.007769,((Gerronema_sp__TU_112037__JQ657793:0.0364172151,((((Megacollybia_clitocyboidea__TENN062231_HOLOTYPE__NR_119690:0.0000020554,Megacollybia_clitocyboidea__HMJAU4024_TENN62230__EU623670:0.0015038050)98:0.007680,(((Megacollybia_marginata__PRM_860926__LT854022:0.0000028325,((Megacollybia_marginata__HR_91624__LT854050:0.0000028325,(Megacollybia_marginata__HR_91607__LT854051:0.0000000000,Megacollybia_marginata__PRM_859785__LT854046:0.0000000000):0.000003)0:0.000003,((((Megacollybia_marginata__HR_90203__LT854047:0.0000000000,Megacollybia_marginata__LE_202274__EU623688:0.0000000000):0.000000,Megacollybia_marginata__TENN_060752_HOLOTYPE__NR_119691:0.0000000000):0.000000,Megacollybia_marginata__TFB7206_TENN58493__EU623689:0.0000000000):0.000002,Megacollybia_sp__BRNM_747514__LT854055:0.0010573377)0:0.000001)0:0.000003)0:0.000957,Megacollybia_platyphylla__PRM_920937__LT854041:0.0000025973)0:0.000109,(((Megacollybia_platyphylla__PRM_924408__LT854019:0.0000028325,((Megacollybia_platyphylla__BRNM_737654__LT854048:0.0000000000,Megacollybia_platyphylla__BRNM_766972__LT854049:0.0000000000):0.000002,((Megacollybia_platyphylla__BRNM_788384__LT854044:0.0000000000,Megacollybia_platyphylla__LE212071__EU623699:0.0000000000):0.000002,Megacollybia_platyphylla__TFB11569_TENN59541__EU623691:0.0015068044)0:0.000002)0:0.000002)0:0.000003,(Megacollybia_platyphylla__C45901__AM946457:0.0000000000,Megacollybia_platyphylla__GLM_45963__AY207239:0.0000000000):0.000003)0:0.000003,Megacollybia_platyphylla__HR_103494__LT854040:0.0000025973)90.2:0.004305)76.2:0.001400)73.2:0.001422,(Megacollybia_fallax__MICH_45002__EU623714:0.0000020554,Megacollybia_fallax__AN11591__EU623716:0.0014852594)87.6:0.003017)84.9:0.004543,((((((((Megacollybia_rodmanii__TENN_059430_HOLOTYPE__NR_119695:0.0015228915,Megacollybia_rodmanii__CIF2004_71_FCME25109__EU623782:0.0000020554)0:0.000002,Megacollybia_rodmanii__AFTOL_ID_560_TENN59432__DQ249275:0.0000023653)0:0.000002,Megacollybia_rodmanii__PRM_861168__LT854056:0.0000028325)0:0.000002,(Megacollybia_rodmanii__BRNM_781115__LT854025:0.0000000000,Megacollybia_rodmanii__AFTOL_ID_534_PBM2431__AY702016:0.0000000000):0.000003)0:0.000002,Megacollybia_rodmanii__DAOM195782__AF261366:0.0000025973)0:0.000002,Megacollybia_rodmanii__PRM_861169__LT854059:0.0000028325)6.7:0.001465,Megacollybia_subfurfuracea__TENN059558_HOLOTYPE__NR_119694:0.0030513263)74.9:0.002111,Megacollybia_texensis__DPL7405_TENN62058__EU623726:0.0072383080)100:0.025686)98.6:0.017579)0:0.000002,(Gerronema_strombodes__TENN_62207__FJ596790:0.0050108566,(Gerronema_strombodes__DJL05NC72__EU623639:0.0000020554,Gerronema_strombodes__TFB_12519_TENN_60718__EU623640:0.0000020554)99.5:0.017289)98.6:0.012556)95.9:0.008807)0:0.000003)71.7:0.000849,Gerronema_wildpretii__BRNM_788347__LT854045:0.0092475379)21.7:0.002191,Gerronema_xanthophyllum__PRM_924657__LT854023:0.0095653689)100:0.064303)0:0.000003)93.8:0.029940,((((Clitocybula_flavoaurantia__IB_Contu_18_9_2002__LT854058:0.0000023653,((Clitocybula_flavoaurantia__D__HM191743:0.0000000000,Clitocybula_flavoaurantia__LE_262757__HM191745:0.0000000000):0.000000,Clitocybula_flavoaurantia__GDOR_TYPE__HM191744:0.0000000000):0.000003)81.8:0.002611,Clitocybula_taniae__BCN_SCM_B_4064__LT854057:0.0018190710)98.5:0.034064,(Clitocybula_sulcata__CAL_1246_HOLOTYPE__KR029720:0.0914809947,Clitocybula_lenta__BOZ_EPITYPE__LT854032:0.0278197243)88.9:0.035921)95.7:0.035760,Clitocybula_sp__KA12_0435__KR673482:0.0480301081)65.8:0.022479)97.6:0.046528,(Hemimycena_gracilis__AFTOLID_1732_PBM_2715_CUW__DQ490623:0.0609457869,Mycena_olida__KA131261__KR673718:0.0513616206)93.7:0.033913)66.8:0.013365,((Gamundia_leucophylla__OSC_112535__EU669424:0.0616264709,Myxomphalia_maura__DAOM187839__AF261378:0.0165710263)99.8:0.093079,(((Hydropus_cf_scabripes__AFTOL_ID_535_PBM2513__DQ404389:0.0000021336,Hydropus_trichoderma__855__JF908049:0.0017462687)90.9:0.013608,Mycena_aurantiidisca__AFTOL_ID_1685_PBM_1282_WT__DQ470811:0.0796973216)68.3:0.011739,Gerronema_viridilucens__novoucher__EF514207:0.0211223125)85.5:0.027426)55.2:0.008028)85.1:0.013956,Pleurotopsis_longinqua__RV95_473__AF042604:0.0266502005)43.2:0.005892,(Clitocybula_lignicola__LE_262727__HM191731:0.0000020554,Clitocybula_lignicola__LE_6625__HM191732:0.0000020554)99.6:0.065376)77.9:0.024646,Gymnopus_contrarius__AFTOL_ID_1758_PBM_2711_CU__DQ457670:0.0586021000);'
assert hashlib.sha256((TREE+"\n").encode()).hexdigest()=="788934c5edaa5b339038f06ceff5b6e34c129d0df056045439e85be2ba40075c"
def parse(s):
    i=0; stack=[]; root=None; node=None
    def new(): return {"ch":[], "name":None, "label":None}
    cur=new(); root=cur
    while i<len(s):
        c=s[i]
        if c=='(':
            n=new(); cur["ch"].append(n); n["par"]=cur; cur=n; i+=1
        elif c==',':
            n=new(); p=cur["par"]; p["ch"].append(n); n["par"]=p; cur=n; i+=1
        elif c==')':
            cur=cur["par"]; i+=1
            m=re.match(r"[^:,();]*", s[i:]).group(0); cur["label"]=m or None; i+=len(m)
        elif c==':':
            m=re.match(r":[0-9.eE+-]+", s[i:]).group(0); i+=len(m)
        elif c==';': break
        else:
            m=re.match(r"[^:,();]+", s[i:]).group(0); cur["name"]=m; i+=len(m)
    return root["ch"][0] if len(root["ch"])==1 and root["name"] is None and root["label"] is None and False else root
root=parse(TREE)
def leaves(n): return [n["name"]] if not n["ch"] else [x for c in n["ch"] for x in leaves(c)]
ALL=frozenset(leaves(root))
splits={}
def walk(n):
    for c in n["ch"]:
        if c["ch"]:
            L=frozenset(leaves(c)); splits[L]=c["label"]; splits[ALL-L]=c["label"]; walk(c)
walk(root)
OTHER_SP={"LT854018","JF730324","LT854024","EU623637","EU623638"}
acc=lambda s: s.split("__")[-1]
G={
 "Clitocybula s.str. (with Clitocybula sp.)": lambda s: s.startswith(("Clitocybula_lacerata","Clitocybula_familia","Clitocybula_abundans","Clitocybula_oculus","Clitocybula_aff_lacerata")) or acc(s) in OTHER_SP,
 "Megacollybia": lambda s: s.startswith("Megacollybia"),
 "Leucoinocybe (lenta, taniae, flavoaurantia, sulcata)": lambda s: s.startswith(("Clitocybula_lenta","Clitocybula_taniae","Clitocybula_flavoaurantia","Clitocybula_sulcata")),
 "Lignomphalia (C. lignicola)": lambda s: s.startswith("Clitocybula_lignicola"),
 "C. taniae + C. flavoaurantia": lambda s: s.startswith(("Clitocybula_taniae","Clitocybula_flavoaurantia")),
 "Trogia": lambda s: s.startswith("Trogia"),
 "C. lacerata alone": lambda s: s.startswith("Clitocybula_lacerata"),
 "European C. abundans alone": lambda s: s.startswith("Clitocybula_abundans"),
 "M. platyphylla alone": lambda s: s.startswith("Megacollybia_platyphylla"),
 "M. rodmanii alone": lambda s: s.startswith("Megacollybia_rodmanii"),
}
out={}
for k,f in G.items():
    S=frozenset(x for x in ALL if f(x))
    out[k]={"n":len(S),"clade":S in splits,"sh_alrt":splits.get(S)}
json.dump(out, open("antonin2019_group_check.json","w"), indent=1)
out
