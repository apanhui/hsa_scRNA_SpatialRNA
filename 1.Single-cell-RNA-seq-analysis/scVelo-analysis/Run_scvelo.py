def main(conf_file):
	###### 读取配置文件 ######
	scvlib.Log(">>> Start Pipeline <<<")
	parameter = scvlib.read_yaml(conf_file)
	parameter = scvlib.pre_set(parameter)
	print(parameter)

	######## 导入对象 ########
	scvlib.Log(">>> Loading file <<<")
	adata = scv.read(parameter["loom_file"],cache=True)
	adata.var_names = adata.var.geneid.to_list()
	
	####### 数据预处理 #######
	scvlib.Log(">>>  Preprocess the Data <<<")
	scvlib.fun_pre(adata,parameter)
	if "seurat_color" in parameter:
		scvlib.set_color(adata,parameter)
	print(adata.uns.keys())

	#### 稳态模型 ####
	if "all" in parameter["analysis"] or "deterministic" in parameter["analysis"]:
		scvlib.Log(">>> Start deterministic analysis <<<")
		adata=scvlib.fun_det_sto(adata,parameter,mode="deterministic")
		print(adata)
		scvlib.Log(">>> Finish deterministic analysis <<<")
	#### 随机模型 ####
	if "all" in parameter["analysis"] or "stochastic" in parameter["analysis"]:
		scvlib.Log(">>> Start stochastic analysis <<<")
		adata=scvlib.fun_det_sto(adata,parameter,mode="stochastic")
		print(adata)
		scvlib.Log(">>> Finish stochastic analysis <<<")
	#### 动态模型 ####
	if "all" in parameter["analysis"] or "dynamical" in parameter["analysis"]:
		scvlib.Log(">>> Start dynamical analysis <<<")
		adata=scvlib.fun_dynamical(adata,parameter)
		print(adata)
		scvlib.Log(">>> Finish dynamical analysis <<<")
	
	scvlib.Log(">>> All done! <<<")

	
if __name__ == "__main__":
	import sys
	import os
	## 参数
	if len(sys.argv) != 3:
		print("\n\t"+" ".join(["usage :", sys.executable, sys.argv[0],"<conf>", "<outdir>"])+"\n")
		sys.exit()
	else:
		conf_file = sys.argv[1]
		outdir    = sys.argv[2]
	## 输入文件
	if os.path.exists(conf_file):
		conf_file=os.path.abspath(conf_file)
	else:
		print("conf_file not exists\n")
		sys.exit()
	## 输出文件夹
	if not os.path.exists(outdir):
		os.mkdir(outdir)

	import scvelo as scv
	import scanpy as sc
	scv.settings.verbosity = 3          # show errors(0), warnings(1), info(2), hints(3)
	scv.settings.presenter_view = True  # set max width size for presenter view
	scv.set_figure_params('scvelo')     # for beautified visualization
	
	os.chdir(outdir)
	
	import scvelo_lib as scvlib
	main(conf_file)
