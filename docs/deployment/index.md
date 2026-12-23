---
title: Deployment
description: Deploy ClawBio to Docker, Railway, or your own private cloud.
options:
  - icon: 🐳
    title: Docker
    details: Containerise ClawBio with Docker and docker-compose. Volume mounts for genomic data, GPU passthrough for ML skills.
    link: '#docker-deployment'
  - icon: 🚂
    title: Railway
    details: One-click cloud deployment with persistent storage, environment variables, and custom domains.
    link: '#railway-deployment'
  - icon: 🔒
    title: Private cloud
    details: Self-hosted on AWS, GCP, or Azure. Kubernetes, VPN, and air-gapped options for sensitive genomic data.
    link: '#private-cloud-deployment'
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme-without-fonts'
</script>

# Deployment

Run ClawBio beyond your laptop. Choose the deployment option that fits your needs.

<VPFeatures :features="$frontmatter.options" />

## Which Option?

| Requirement               | Docker | Railway | Private Cloud |
| ------------------------- | ------ | ------- | ------------- |
| Local development         | ✅     | —       | —             |
| Quick cloud deploy        | —      | ✅      | —             |
| GPU for ML skills         | ✅     | —       | ✅            |
| Data residency compliance | —      | —       | ✅            |
| Air-gapped / no internet  | —      | —       | ✅            |
| Cost                      | Free   | ~$5/mo  | Variable      |

<!--@include: @/.vitepress/parts/deployment/docker.md-->

<!--@include: @/.vitepress/parts/deployment/railway.md-->

<!--@include: @/.vitepress/parts/deployment/private-cloud.md-->
