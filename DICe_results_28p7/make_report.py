"""Build the offline comparison report from the measured data tables."""
import base64,html
from compare import read,ROOT
results={row['case']:row for row in read(ROOT/'comparison.csv')}
pool=read(ROOT/'analysis/pooled_zero.csv')[0]
water=[('正面','water_front'),('左前','water_left'),('右前','water_right')]
zero=['正面重复','左前','右前','低位正面','高位正面','高位右前','高位左前']
def img(name,alt):
    data=base64.b64encode((ROOT/'analysis'/(name+'.png')).read_bytes()).decode('ascii')
    return f'<img src="data:image/png;base64,{data}" alt="{alt}">'
def table(head,rows):
    top=''.join('<th>'+v+'</th>' for v in head)
    body=''.join('<tr>'+''.join('<td>'+str(s)+'</td>' for s in row)+'</tr>' for row in rows)
    return '<div class="scroll"><table><thead><tr>'+top+'</tr></thead><tbody>'+body+'</tbody></table></div>'
def fmt(row,name,pattern='.4f'):
    return format(float(row[name]),pattern).replace('-','−')
def vals(row,keys):
    return [fmt(row,k) for k in keys.split()]
bends=[]; totals=[]; strain=[]; drift=[]
for name,key in water:
    r=results[key]
    bends.append([name,*vals(r,'custom_bend_mm dice_bend_mm delta_bend_mm'),f"{100*abs(float(r['delta_bend_mm'])/float(r['custom_bend_mm'])):.2f}%",fmt(r,'bend_profile_rmse_mm')])
    totals.append([name,*vals(r,'custom_down_mm dice_down_mm delta_down_mm v_rmse_mm')])
    for alg,title in [('custom','自写 DIC'),('dice','DICe')]:
        strain.append([name,title]+[fmt(r,alg+'_'+s+'_exx_pct','+.3f') for s in ('top','mid','bottom')])
for i,name in enumerate(zero,1):
    r=results['zero_g'+str(i)]
    drift.append([f'G{i}　{name}',*vals(r,'custom_vector_rms_mm dice_vector_rms_mm custom_exx_rms_pct dice_exx_rms_pct custom_bend_mm dice_bend_mm')])
drift.append(['G2–G7　合并',*vals(pool,'custom_vector_rms_mm dice_vector_rms_mm custom_exx_rms_pct dice_exx_rms_pct'),'—','—'])
assert len(results)==10 and all(int(r['n_common'])==255 and int(r['n_strain'])==243 for r in results.values())
page="""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>DICe 与自写 DIC 的同图对比</title>
<style>
*{box-sizing:border-box}body{margin:0 auto;padding:32px 5%;max-width:1220px;color:#193448;font:16px/1.76 "Microsoft YaHei",sans-serif}header{border-top:5px solid #116b62;padding-top:14px}small,h3{color:#10665e}h1{font-size:clamp(23px,3vw,34px);line-height:1.35;margin:10px 0}h2{border-top:1px solid #d5e0e7;margin-top:32px;padding-top:20px;font-size:23px}h3{font-size:17px}p{margin:12px 0}strong{color:#095f57}.lead{background:#edf6f5;padding:16px 21px;border-left:4px solid #11746a}img{width:100%;margin:15px 0 3px}.scroll{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px;white-space:nowrap}td,th{padding:9px 12px;text-align:right;border-bottom:1px solid #dce5eb}td:first-child,th:first-child{text-align:left}th{background:#eff4f7;color:#314c61}tbody tr:hover{background:#f7fbfb}a{color:#155682}.note{font-size:14px;color:#496374}code{overflow-wrap:anywhere}footer{margin-top:24px;padding-top:12px;border-top:1px solid #d5e0e7}
@media print{body{padding:0;font-size:10pt}table{font-size:8pt}td,th{padding:5px}.scroll{overflow:visible}h2{break-after:avoid}.next{break-before:page}img,table{break-inside:avoid}img{max-height:85mm;object-fit:contain}}
</style>
<header><small>VISION BASED 3D MEASUREMENTS　 /　2026 年 12 月 12 日</small>
<h1>水瓶加载与相机零漂实验<br>DICe 与自写 DIC 的同图对比</h1></header>
<p class="lead"><strong>两套算法给出的跨中相对下挠最大相差 0.0102 mm。</strong>移动相机后，两套方法均测得约 0.163 mm 的无载残余位移。算法对同一批图像给出了相近结果，仍需单独评价几何校正和实验装置带来的误差。</p>
<p>使用 12 月 9 日的 16 张水瓶实验照和 28 张无载实验照。10 组对照均有 255 个共同有效位移点、85 列挠度和 243 个可计算应变的点。表中差值均按 DICe 减自写 DIC 计算，向下为正。小数位数用于核对两套算法的差异。</p>
<h2>01　跨中相对下挠</h2>
<p>各视角共用正面无载基准。先逐列取上、中、下三层竖向位移的中位数，扣除两端观察带（板长 5%–15%、85%–95%）代表点构成的直线，再在中央带（45%–55%）取中位数。</p>"""
page+=table(['视角','自写 DIC / mm','DICe / mm','差值 / mm','相对自写值的绝对差','整条曲线 RMSE / mm'],bends)
page+=img('water_profiles','三视角沿板长的相对下挠和算法差值曲线')
page+='<p>两种算法都给出右前读数高于正面的结果，跨视角之差约 0.20 mm，大于同一视角内两种算法的差异。相机位置与拍摄时刻都在变化，本实验无法分离这两项影响。</p>'
page+='<h3>中央散斑相对固定支架的总下移</h3>'
page+=table(['视角','自写 DIC / mm','DICe / mm','差值 / mm','全场竖向位移 RMSE / mm'],totals)
page+='<p class="note">中心手测净距减少 4.98 mm，照片可见前缘中点净距减少 5.083 mm。两者包含支承坐实等因素，适合与总下移对照。手测和照片的加载轮次、测点沿板宽的位置未确认，不能用 4.98 mm 直接验证扣除两端后的相对下挠。</p>'
page+='<h2 class="next">02　无载移动相机的残余量</h2><p>G1 对比同机位前两帧与后两帧的均值。G2–G7 分别用各组四帧的均值对比 G1 四帧的均值。六组共 1,530 个位移点、1,458 个应变点。位移为二维位移矢量 RMS，应变为表观轴向应变 RMS。末两列保留虚假下挠的正负号。</p>'
page+=table(['无载机位','自写位移 / mm','DICe 位移 / mm','自写应变 / %','DICe 应变 / %','自写下挠 / mm','DICe 下挠 / mm'],drift)
page+=img('zero_comparison','各机位无载残余位移和表观轴向应变 RMS')
page+=f"""<p>合并 G2–G7 的全部有效点后，两套方法在同一点上的位移矢量差 RMS 为 <strong>{fmt(pool,'vector_difference_rms_mm')} mm</strong>，应变差 RMS 为 <strong>{fmt(pool,'exx_difference_rms_pp')} 个百分点</strong>。两个算法各自 RMS 接近，并不意味着每个测点完全重合。</p>
<h2>03　加载后的中央表观轴向应变</h2>"""
page+=table(['视角','位移来源','上层 / %','中层 / %','下层 / %'],strain)
page+='<p>正面与左前的中央上层受压、下层受拉。右前的上层符号在两种方法中都翻转，且对应方向 G3 无载时的虚假应变 RMS 约 0.80%。因此建议用正面结果解释拉压方向，保留斜视结果说明测量局限。无载残余量不宜直接从加载读数中扣除。</p>'
page+='''<h2>04　数据处理与复核</h2>
<p>校正后图幅 2361 × 601 px，实测 AprilTag 黑框边长 28.7 mm，对应 0.11958333 mm/px。保留相同参考图、子区中心和 53 × 53 px 窗口。水瓶与零漂采用各自的坐标文件。每组均值图在每帧透视补偿后计算。</p>
<p>自写 DIC 采用平移匹配和亚像素峰值细化。DICe v2.0-beta.16 采用特征匹配初始化、局部仿射形函数和 ZNSSD，允许平移、旋转、正应变和剪切。每组独立运行。按参考像素坐标配对，仅接收位移有限且 SIGMA 非负的点。全部 2,550 个坐标配对成功。原始状态码和匹配统计保留在数据包内。</p>
<p>两套位移统一按同层水平方向局部线性拟合计算表观轴向应变，标距 160 px（19.13 mm），至少五个点并跨越 120 px。端部缺少双侧邻点时不报告应变。本次比较检验了位移算法及其在同一后处理下的结果，DICe 内置的独立应变计算未参与。共享的标定、位姿、投影面和尺度可能造成共同偏差。</p>
<footer class="note"><a href="https://github.com/dicengine/dice/releases/tag/v2.0">DICe 官方版本</a>　·　<a href="https://github.com/Mengduo-Z/vision-3d-camera-calibration/tree/d79667166c6d0e36d8ac04ee39a164e70a1142f5">实验输入和自写 DIC 版本</a></footer></html>'''
(ROOT/'report.html').write_text(page,encoding='utf-8')
