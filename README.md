<h1 align="center">Continuous Gaussian Process Pre-Optimization for Asynchronous Event-Inertial Odometry</h1>

<p align="center">
    <a>Zhixiang Wang</a><sup>1,2</sup> &emsp;&emsp;
    <a>Xudong Li</a><sup>1,2</sup> &emsp;&emsp;
    <a>Yizhai Zhang</a><sup>1,2*</sup> &emsp;&emsp;
    <a>Fan Zhang</a><sup>1,2</sup> &emsp;&emsp;
    <a>Panfeng Huang</a><sup>1,2</sup>
</p>

<p align="center">
    <sup>1</sup>Northwestern Polytechnical University, <sup>2</sup>Research Center for Intelligent Robotics
</p>

<p align="center">
    <sup>*</sup>Corresponding Author
</p>

<div align="center">
  <img src="./figs/visual_abs.png" width="95%" />
</div>

<h3 align="center">
  <a href="https://ieeexplore.ieee.org/abstract/document/11242034">Paper</a> 
  | <a href="https://www.bilibili.com/video/BV19aF6zXEzP/?spm_id_from=333.1387.upload.video_card.click&vd_source=912f2228538c259e40c7be70e048d466">Video</a> 
  </h3>

## Abstract
Event cameras, as bio-inspired sensors, are asynchronously triggered with high-temporal resolution compared to intensity cameras. Recent work has focused on fusing the event measurements with inertial measurements to enable ego-motion estimation in high-speed and HDR environments. However, existing methods predominantly rely on IMU preintegration designed mainly for synchronous sensors and discrete-time frameworks. In this paper, we propose GPO, **a continuous-time preintegration framework that can efficiently achieve tightly-coupled fusion of fully asynchronous sensors**. Concretely, we model the preintegration as two local Temporal Gaussian Process (TGP) trajectories and leverage a light-weight two-step optimization to infer the continuous preintegration pseudo-measurements. We show that the Jacobians of arbitrary queried states can be naturally propagated using our framework, which enables GPO to be involved in the asynchronous fusion. Our method realizes a linear and constant time cost for optimization and query, respectively. To further validate the proposal, we leverage GPO to design an asynchronous event-inertial odometry and compare with other asynchronous fusion schemes. Experiments conducted on both public and own-collected datasets demonstrate that the proposed GPO offers significant advantages in terms of accuracy and efficiency, outperforming existing approaches in handling asynchronous sensor fusion.

## Features
- ✅ Continuous-time preintegration framework
- ✅ Tightly-coupled fusion of asynchronous sensors
- ✅ Efficient for query and optimization
- ✅ Natural propagation of Jacobians of arbitrary queried states

## Updates
- [x] Paper
- [x] Video demo
- [x] Core algorithm implementation
- [x] Release raw trajectory results for [AsynEIO,2025](https://ieeexplore.ieee.org/abstract/document/11123158)

## Run the Evaluation
The trajectory evaluation process of this project is powered by the [rpg_trajectory_evaluation toolbox](https://github.com/uzh-rpg/rpg_trajectory_evaluation.git) developed by the Robotics and Perception Group (UZH). This repository integrates a customized version of rpg_trajectory_evaluation. We have modified it to simultaneously generate comprehensive error tables for both rotation (orientation) and translation estimation. The evaluation pipeline has been tested on Ubuntu 20.04 with Python 3.9.18.
```bash
git clone https://github.com/NPU-RCIR/GPO-Preint.git
cd GPO-Preint/scripts/rpg_vio_traj_evaluation
python scripts/analyze_trajectories.py hku_AsynEIO.yaml --output_dir=./results/hku_AsynEIO --results_dir=./results/hku_AsynEIO --platform laptop --plot_trajectories --odometry_error_per_dataset --rmse_table --recalculate_errors
```

## Citation
If you find this work useful, please cite our paper:

```bib
@article{wang2025continuous,
  title={Continuous Gaussian process pre-optimization for asynchronous event-inertial odometry},
  author={Wang, Zhixiang and Li, Xudong and Zhang, Yizhai and Zhang, Fan and Huang, Panfeng},
  journal={IEEE Robotics and Automation Letters},
  volume={11},
  number={1},
  pages={282--289},
  year={2025},
  publisher={IEEE}
}

@article{wang2025asyneio,
  title={AsynEIO: Asynchronous Monocular Event-Inertial Odometry Using Gaussian Process Regression}, 
  author={Wang, Zhixiang and Li, Xudong and Zhang, Yizhai and Zhang, Fan and Huang, Panfeng},
  journal={IEEE Transactions on Robotics}, 
  volume={41},
  number={},
  year={2025},
  pages={5020-5039},
  publisher={IEEE}
}
```
